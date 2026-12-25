// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a scene draws, in solver-neutral terms (STAR-CCM+: a scene with displayers; Fluent: graphics
//! objects in a window). A [`FieldScene`] is a list of [`Displayer`]s. Each draws one [`Shape`] (part
//! surfaces, a section plane, an isosurface, streamlines, vectors, a threshold) coloured by a field
//! or in one colour. `fluidcraft-post` turns a scene plus a solution snapshot into triangles and lines.
//!
//! Fields are named as the solver gives them ("Velocity", "Pressure", ...), as the built-in derived
//! fields of `fluidcraft-post` ("Vorticity", "Q-criterion", ...) or as a [`FieldFunction`] of the case.

use crate::objects::Named;
use serde::{Deserialize, Serialize};

fn yes() -> bool {
    true
}

fn one() -> f64 {
    1.0
}

fn velocity() -> String {
    "Velocity".into()
}

/// A scene: displayers drawn together in one 3D view.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FieldScene {
    #[serde(default)]
    pub displayers: Vec<Displayer>,
    /// Where the camera looks from when the scene opens.
    #[serde(default)]
    pub view: View,
    /// Draw the outline of the domain.
    #[serde(default = "yes")]
    pub outline: bool,
    /// Draw the x, y, z axes in a corner.
    #[serde(default = "yes")]
    pub axes: bool,
    /// Background colour (red, green, blue, 0..1); none = the window's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub background: Option<[f32; 3]>,
    /// Text placed on the view (STAR-CCM+: text annotations).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub annotations: Vec<Annotation>,
    /// How surfaces are lit (STAR-CCM+: the scene's lights); none = the standard headlight.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lighting: Option<Lighting>,
    /// Save a picture of the scene every so often while the case runs (STAR-CCM+: the scene's
    /// hardcopy update; Fluent: a solution animation saved as pictures); none = no pictures.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hardcopy: Option<Hardcopy>,
    /// Clip planes: each hides what lies on one side of it, in every displayer that is clipped
    /// ([`Displayer::clipped`]). At most [`MAX_CLIP_PLANES`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub clip: Vec<ClipPlane>,
    /// The size, text scale and background of the last picture saved from the scene.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub picture: Option<PictureSpec>,
    /// Draw a mirror copy of everything at each symmetry boundary of the setup's domain (a half
    /// model shows whole), besides the displayers' own mirrors ([`Displayer::mirror`]).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub mirror_at_symmetry: bool,
}

impl Default for FieldScene {
    fn default() -> Self {
        FieldScene {
            displayers: vec![],
            view: View::default(),
            outline: true,
            axes: true,
            background: None,
            annotations: vec![],
            lighting: None,
            clip: vec![],
            picture: None,
            mirror_at_symmetry: false,
            hardcopy: None,
        }
    }
}

/// Pictures of a scene saved as the case runs ("Save a picture every"): each a PNG file in the
/// run's folder, `pictures/<scene>/<step>.png`, drawn from the fields of that step as the scene
/// shows them, with its stored view.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Hardcopy {
    /// A picture every this many `unit`s.
    pub every: f64,
    #[serde(default)]
    pub unit: PictureUnit,
    /// Size of each picture, pixels.
    #[serde(default = "picture_width")]
    pub width: u32,
    #[serde(default = "picture_height")]
    pub height: u32,
}

/// What [`Hardcopy::every`] counts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PictureUnit {
    /// Time steps (iterations of a steady run).
    #[default]
    Steps,
    /// Seconds of simulated (physical) time.
    SimSeconds,
}

fn picture_width() -> u32 {
    1280
}

fn picture_height() -> u32 {
    720
}

impl Default for Hardcopy {
    /// Every 100 steps, 1280 × 720 pixels.
    fn default() -> Self {
        Hardcopy { every: 100.0, unit: PictureUnit::Steps, width: picture_width(), height: picture_height() }
    }
}

impl Hardcopy {
    /// The interval as a saved state's ([`crate::results::SaveFieldsSettings`]), which times them
    /// alike: steps counted from the run's start, simulated time on whole multiples.
    pub fn interval(&self) -> crate::results::SaveFieldsSettings {
        let unit = match self.unit {
            PictureUnit::Steps => crate::results::SaveUnit::Steps,
            PictureUnit::SimSeconds => crate::results::SaveUnit::SimSeconds,
        };
        crate::results::SaveFieldsSettings { every: self.every, unit, keep: 0 }
    }

    /// In words: "every 50 steps, 1280 × 720".
    pub fn describe(&self) -> String {
        let n = if self.every == self.every.round() { format!("{:.0}", self.every) } else { format!("{}", self.every) };
        let unit = match self.unit {
            PictureUnit::Steps if self.every == 1.0 => "step",
            PictureUnit::Steps => "steps",
            PictureUnit::SimSeconds => "s of simulated time",
        };
        format!("every {n} {unit}, {} × {}", self.width, self.height)
    }
}

/// The most clip planes a scene has (STAR-CCM+ has six).
pub const MAX_CLIP_PLANES: usize = 6;

/// A clip plane: it hides what lies on the side its `normal` points to (so "Hide X > 0" has
/// normal +X through a point at X = 0), and keeps the other side. m.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ClipPlane {
    /// A point on the plane, m.
    pub point: [f64; 3],
    /// Which way it points: what lies this way from the plane is hidden. Need not be of length 1.
    pub normal: [f64; 3],
    #[serde(default = "yes")]
    pub enabled: bool,
}

impl ClipPlane {
    /// The plane across `axis` (0 X, 1 Y, 2 Z) at `at`, hiding what lies on the positive side
    /// (`hide_positive`) or the negative side of it.
    pub fn across(axis: usize, at: f64, hide_positive: bool) -> ClipPlane {
        let mut point = [0.0; 3];
        point[axis % 3] = at;
        let mut normal = [0.0; 3];
        normal[axis % 3] = if hide_positive { 1.0 } else { -1.0 };
        ClipPlane { point, normal, enabled: true }
    }

    /// The axis the plane lies across (0 X, 1 Y, 2 Z), and whether it hides the positive side,
    /// when it is square to an axis.
    pub fn axis_aligned(&self) -> Option<(usize, bool)> {
        (0..3).find_map(|a| {
            let others = (0..3).filter(|k| *k != a).all(|k| self.normal[k] == 0.0);
            (others && self.normal[a] != 0.0).then_some((a, self.normal[a] > 0.0))
        })
    }

    /// "Hide X > 0.25 m" for a plane square to an axis, else the normal.
    pub fn label(&self) -> String {
        match self.axis_aligned() {
            Some((a, pos)) => format!("Hide {} {} {}", ["X", "Y", "Z"][a], if pos { ">" } else { "<" }, crate::scene::num_text(self.point[a])),
            None => format!("Hide beyond a plane with normal ({}, {}, {})", num_text(self.normal[0]), num_text(self.normal[1]), num_text(self.normal[2])),
        }
    }

    /// Signed distance of `p` from the plane, positive on the side that is hidden (in units of
    /// the normal's length, so it is a distance in m when the normal has length 1); NaN for a
    /// normal with no length.
    pub fn distance(&self, p: [f64; 3]) -> f64 {
        let n = (self.normal[0] * self.normal[0] + self.normal[1] * self.normal[1] + self.normal[2] * self.normal[2]).sqrt();
        if !(n > 0.0 && n.is_finite()) {
            return f64::NAN;
        }
        ((p[0] - self.point[0]) * self.normal[0] + (p[1] - self.point[1]) * self.normal[1] + (p[2] - self.point[2]) * self.normal[2]) / n
    }
}

/// A number for a label: plain, without trailing zeros.
pub fn num_text(v: f64) -> String {
    let s = format!("{v:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s.is_empty() || s == "-0" { "0".into() } else { s.to_string() }
}

/// A mirror copy of a displayer: what it draws, reflected in the plane across `normal` at `at`
/// (STAR-CCM+: a symmetry transform), so a half model shows whole. Vectors are reflected
/// component by component; components that point across the plane change sign (Velocity Y
/// across Y = 0).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Mirror {
    pub normal: MirrorAxis,
    /// Where the plane cuts the axis, m.
    #[serde(default)]
    pub at: f64,
}

/// The axis a mirror plane is square to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MirrorAxis {
    X,
    Y,
    Z,
}

impl MirrorAxis {
    pub fn index(self) -> usize {
        self as usize
    }

    pub fn name(self) -> &'static str {
        ["X", "Y", "Z"][self.index()]
    }
}

impl Mirror {
    /// "Mirror about Y = 0".
    pub fn label(&self) -> String {
        format!("Mirror about {} = {}", self.normal.name(), num_text(self.at))
    }

    /// `p` reflected in the plane.
    pub fn point(&self, p: [f32; 3]) -> [f32; 3] {
        let a = self.normal.index();
        let mut q = p;
        q[a] = (2.0 * self.at) as f32 - p[a];
        q
    }

    /// A direction (a normal, a vector) reflected: its component across the plane flips.
    pub fn direction(&self, v: [f32; 3]) -> [f32; 3] {
        let mut q = v;
        q[self.normal.index()] = -v[self.normal.index()];
        q
    }

    /// Whether `component` of a vector or tensor field changes sign in the mirror copy: a vector's
    /// component along the normal, a tensor's component with exactly one index along it.
    pub fn flips(&self, component: Component) -> bool {
        let a = self.normal.index();
        if let Some(i) = component.vector_index() {
            return i == a;
        }
        match component.tensor_index() {
            Some(k) => ((k / 3 == a) as u8 + (k % 3 == a) as u8) == 1,
            None => false,
        }
    }
}

/// How a picture saved from a scene is made: its size, how big its text is and whether the
/// background is see-through. The scene keeps the last one.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PictureSpec {
    /// Pixels across.
    pub width: u32,
    /// Pixels high.
    pub height: u32,
    /// Text and line size as a multiple of what the screen shows; none = grows with the picture's
    /// width over the screen's width, so a 4K picture looks like the screen.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub text_scale: Option<f32>,
    /// A background with no colour, so the picture lays over any other (PNG with transparency).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub transparent: bool,
}

impl Default for PictureSpec {
    fn default() -> Self {
        PictureSpec { width: 1920, height: 1080, text_scale: None, transparent: false }
    }
}

impl PictureSpec {
    /// The ready-made sizes: name, width, height.
    pub const PRESETS: [(&'static str, u32, u32); 2] = [("1920 x 1080", 1920, 1080), ("3840 x 2160", 3840, 2160)];

    /// The text scale to draw with for a view `screen_width` pixels wide: the given one, else the
    /// picture's width over the screen's, kept between a quarter and 8.
    pub fn text_scale_for(&self, screen_width: f32) -> f32 {
        match self.text_scale {
            Some(k) if k.is_finite() && k > 0.0 => k.clamp(0.1, 16.0),
            _ if screen_width > 1.0 => (self.width as f32 / screen_width).clamp(0.25, 8.0),
            _ => 1.0,
        }
    }
}

/// A scene's light: a headlight along the view direction. `ambient` is the share of a colour every
/// surface shows whichever way it faces (1 = no shading, the colour-bar colour everywhere);
/// `highlight` is the shine: the strength of the glint on surfaces facing the light (0 = matt).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Lighting {
    #[serde(default = "standard_ambient")]
    pub ambient: f32,
    #[serde(default = "standard_highlight")]
    pub highlight: f32,
}

impl Lighting {
    /// The standard headlight.
    pub const STANDARD: Lighting = Lighting { ambient: 0.35, highlight: 0.25 };
    /// No shading: every surface shows its colour-bar colour.
    pub const FLAT: Lighting = Lighting { ambient: 1.0, highlight: 0.0 };

    /// Both numbers kept within 0..1.
    pub fn clamped(self) -> Lighting {
        Lighting { ambient: self.ambient.clamp(0.0, 1.0), highlight: self.highlight.clamp(0.0, 1.0) }
    }
}

impl Default for Lighting {
    fn default() -> Self {
        Lighting::STANDARD
    }
}

fn standard_ambient() -> f32 {
    Lighting::STANDARD.ambient
}

fn standard_highlight() -> f32 {
    Lighting::STANDARD.highlight
}

/// A line of text on a scene's picture (STAR-CCM+: a text annotation). It is placed by fractions
/// of the picture, measured from the picture's first pixel: `x` is the width fraction (0 at the
/// first pixel of a row, 1 at its end) and `y` the height fraction (0 at the first row, 1 at the
/// last). These are the picture's own axes, not the model's X and Y.
///
/// The text may hold placeholders that are filled in when the picture is drawn: `{time}`, `{step}`,
/// `{run}`, `{case}`, `{report:Drag force}` (the report's value with its display unit) and
/// `{report:Drag force:.3}` (the same with 3 decimals). They show the sample nearest the fields
/// drawn: live during a run, the stored run when a case is opened again.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Annotation {
    pub text: String,
    /// Width fraction of the text's middle, 0 to 1, from the picture's first pixel.
    #[serde(default = "half")]
    pub x: f32,
    /// Height fraction of the text's middle, 0 to 1, from the picture's first pixel.
    #[serde(default = "top")]
    pub y: f32,
    /// Text height in points.
    #[serde(default = "text_size")]
    pub size: f32,
}

/// The text of the ready-made annotation "Show time and step" adds to a field scene.
pub const TIME_AND_STEP: &str = "Time {time}, step {step}";

fn half() -> f32 {
    0.5
}
fn top() -> f32 {
    0.05
}
fn text_size() -> f32 {
    16.0
}

impl Annotation {
    pub fn new(text: impl Into<String>) -> Annotation {
        Annotation { text: text.into(), x: half(), y: top(), size: text_size() }
    }
}

impl FieldScene {
    /// Whether the scene carries the ready-made annotation that shows the time and step
    /// ([`TIME_AND_STEP`]).
    pub fn shows_time_and_step(&self) -> bool {
        self.annotations.iter().any(|a| a.text == TIME_AND_STEP)
    }

    /// Add or remove the ready-made annotation that shows the time and step. It sits at the top
    /// in the middle: the colour bars take the bottom in the middle, and the line would be drawn
    /// across their numbers.
    pub fn show_time_and_step(&mut self, on: bool) {
        if !on {
            self.annotations.retain(|a| a.text != TIME_AND_STEP);
        } else if !self.shows_time_and_step() {
            self.annotations.push(Annotation { y: 0.05, x: 0.5, size: 14.0, text: TIME_AND_STEP.into() });
        }
    }

    /// A scene with one displayer.
    pub fn with(d: Displayer) -> FieldScene {
        FieldScene { displayers: vec![d], ..FieldScene::default() }
    }

    /// The displayer called `name`.
    pub fn displayer(&self, name: &str) -> Option<&Displayer> {
        self.displayers.iter().find(|d| d.name == name)
    }

    /// Add displayer `d` after the others, named apart from them ("Hull 2" when there is a
    /// "Hull"), as the scene editor's Add… and Show in scene (`scene.add_displayer`) do. Its
    /// place in the list.
    pub fn add_displayer(&mut self, mut d: Displayer) -> usize {
        d.name = Displayer::unique_name(&self.displayers, &d.name);
        self.displayers.push(d);
        self.displayers.len() - 1
    }

    /// Fields the scene reads (for "is this field available?" checks).
    pub fn fields(&self) -> Vec<&str> {
        let mut v = vec![];
        for d in &self.displayers {
            v.extend(d.fields());
        }
        v.sort();
        v.dedup();
        v
    }

    /// Follow a field (a field function) that was renamed.
    pub fn rename_field(&mut self, old: &str, new: &str) {
        for d in &mut self.displayers {
            d.rename_field(old, new);
        }
    }

    /// Follow a surface or derived part that was renamed.
    pub fn rename_surface(&mut self, old: &str, new: &str) {
        for d in &mut self.displayers {
            d.rename_surface(old, new);
        }
    }

    /// Follow surfaces that were renamed: each name `to` gives a new name for (a renamed part's
    /// `Old/…`). True when one changed.
    pub fn rename_surfaces(&mut self, to: &dyn Fn(&str) -> Option<String>) -> bool {
        let mut hit = false;
        for d in &mut self.displayers {
            hit |= d.rename_surfaces(to);
        }
        hit
    }
}

/// One thing drawn in a scene ("Displayer" in STAR-CCM+).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Displayer {
    pub name: String,
    #[serde(default = "yes")]
    pub visible: bool,
    /// 0 = fully transparent, 1 = opaque.
    #[serde(default = "one")]
    pub opacity: f64,
    pub shape: Shape,
    #[serde(default)]
    pub color: ColorBy,
    /// Also draw the cell edges (the mesh) on sections and surfaces.
    #[serde(default)]
    pub edges: bool,
    /// Width of drawn lines (streamlines, line probes, outlines of points), screen pixels;
    /// 0 = automatic (2 for streamlines).
    #[serde(default, skip_serializing_if = "is_zero_f32")]
    pub line_width: f32,
    /// The scene's clip planes hide part of it (on by default; off draws it whole).
    #[serde(default = "yes")]
    pub clipped: bool,
    /// Also draw it reflected in a plane, as a half model shows whole.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mirror: Option<Mirror>,
    /// Isosurfaces: how many rounds of geometry smoothing (Taubin, which does not shrink the
    /// shape) to apply to the surface; 0 = the surface as the mesh gives it. The colours stay.
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub smooth_geometry: u32,
}

fn is_zero_f32(x: &f32) -> bool {
    *x == 0.0
}

fn is_zero_f64(x: &f64) -> bool {
    *x == 0.0
}

fn is_zero_u32(x: &u32) -> bool {
    *x == 0
}

impl Displayer {
    pub fn new(name: impl Into<String>, shape: Shape, color: ColorBy) -> Displayer {
        Displayer { name: name.into(), visible: true, opacity: 1.0, shape, color, edges: false, line_width: 0.0, clipped: true, mirror: None, smooth_geometry: 0 }
    }

    /// `base`, or `base 2`, `base 3`, … so that it is named apart from displayers `ds`.
    pub fn unique_name(ds: &[Displayer], base: &str) -> String {
        let base = if base.trim().is_empty() { "Displayer" } else { base };
        let taken = |n: &str| ds.iter().any(|d| d.name == n);
        if !taken(base) {
            return base.to_string();
        }
        let stem = base.trim_end_matches(|c: char| c.is_ascii_digit()).trim_end();
        let stem = if stem.is_empty() { base } else { stem };
        (2..).map(|k| format!("{stem} {k}")).find(|n| !taken(n)).unwrap()
    }

    /// Follow a field (a field function) that was renamed.
    pub fn rename_field(&mut self, old: &str, new: &str) {
        let fix = |s: &mut String| {
            if s == old {
                *s = new.to_string();
            }
        };
        match &mut self.shape {
            Shape::Isosurface { field, .. } | Shape::Threshold { field, .. } => fix(&mut field.name),
            Shape::Streamlines { field, .. } | Shape::Vectors { field, .. } | Shape::SurfaceStreamlines { field, .. } => fix(field),
            Shape::Surfaces { .. } | Shape::Section { .. } | Shape::ParticleTracks { .. } | Shape::Model { .. } => {}
        }
        if let ColorBy::Field { field, .. } = &mut self.color {
            fix(&mut field.name);
        }
    }

    /// The names of surfaces and derived parts this displayer draws on, seeds from or puts
    /// arrows on (empty lists stand for every wall and are left out).
    pub fn surface_names(&self) -> Vec<&str> {
        let names: &[String] = match &self.shape {
            Shape::Surfaces { names } | Shape::SurfaceStreamlines { on: names, .. } => names,
            Shape::Streamlines { seeds: Seeds::Surfaces { names, .. }, .. } => names,
            Shape::Vectors { at: VectorSites::Surfaces { names }, .. } => names,
            _ => &[],
        };
        names.iter().map(String::as_str).collect()
    }

    /// Follow a surface or derived part that was renamed.
    pub fn rename_surface(&mut self, old: &str, new: &str) {
        self.rename_surfaces(&|n| (n == old).then(|| new.to_string()));
    }

    /// [`Displayer::surface_names`], to change; None for a displayer that names none.
    pub fn surface_names_mut(&mut self) -> Option<&mut Vec<String>> {
        match &mut self.shape {
            Shape::Surfaces { names } | Shape::SurfaceStreamlines { on: names, .. } => Some(names),
            Shape::Streamlines { seeds: Seeds::Surfaces { names, .. }, .. } => Some(names),
            Shape::Vectors { at: VectorSites::Surfaces { names }, .. } => Some(names),
            _ => None,
        }
    }

    /// Follow surfaces that were renamed: each name `to` gives a new name for. True when one
    /// changed.
    pub fn rename_surfaces(&mut self, to: &dyn Fn(&str) -> Option<String>) -> bool {
        let Some(names) = self.surface_names_mut() else { return false };
        let mut hit = false;
        for n in names.iter_mut() {
            if let Some(m) = to(n) {
                *n = m;
                hit = true;
            }
        }
        hit
    }

    /// Fields this displayer reads.
    pub fn fields(&self) -> Vec<&str> {
        let mut v = vec![];
        match &self.shape {
            Shape::Isosurface { field, .. } | Shape::Threshold { field, .. } => v.push(field.name.as_str()),
            Shape::Streamlines { field, .. } | Shape::Vectors { field, .. } | Shape::SurfaceStreamlines { field, .. } => v.push(field.as_str()),
            Shape::Surfaces { .. } | Shape::Section { .. } | Shape::ParticleTracks { .. } => {}
            // a model shows its own colours: a field colour is not read
            Shape::Model { .. } => return v,
        }
        if let ColorBy::Field { field, .. } = &self.color {
            v.push(field.name.as_str());
        }
        v
    }
}

/// Where a displayer draws.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Shape {
    /// Surfaces by the names the mesh has for them ("House/walls", "domain/z-") and derived parts by
    /// theirs; the name of a boundary or a part stands for its surfaces. Empty = every wall (the
    /// parts).
    Surfaces {
        #[serde(default)]
        names: Vec<String>,
    },
    /// A flat cut through the domain ("Section plane"; Fluent: "Plane surface").
    Section { origin: [f64; 3], normal: [f64; 3] },
    /// Where a field has one value ("Isosurface"), e.g. Q-criterion for vortices or water
    /// fraction 0.5 for the free surface.
    Isosurface { field: FieldRef, value: f64 },
    /// Paths that follow a vector field from seed points ("Streamlines"; Fluent: "Pathlines" for
    /// a steady flow).
    Streamlines {
        /// The vector field followed, usually "Velocity".
        #[serde(default = "velocity")]
        field: String,
        seeds: Seeds,
        #[serde(default)]
        direction: StreamDirection,
        /// Longest path, m; 0 = automatic (twice the domain diagonal).
        #[serde(default)]
        max_length: f64,
        /// Integration step as a fraction of the local cell size; 0 = automatic (0.3). Smaller
        /// follows tight swirls more closely and takes longer.
        #[serde(default, skip_serializing_if = "is_zero_f64")]
        step: f64,
        /// Most steps per path each way; 0 = automatic (10 000).
        #[serde(default, skip_serializing_if = "is_zero_u32")]
        max_steps: u32,
    },
    /// Arrows of a vector field ("Vector displayer"; Fluent: "Vectors").
    Vectors {
        #[serde(default = "velocity")]
        field: String,
        at: VectorSites,
        /// Arrow length per unit of the field (s for velocity); 0 = automatic.
        #[serde(default)]
        scale: f64,
        /// Distance between arrows, m; 0 = automatic (about 40 across the shape).
        #[serde(default)]
        spacing: f64,
        /// Arrows as cones on shafts (STAR-CCM+ "3D arrow") instead of lines.
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        solid: bool,
        /// Only the part of the vector that lies in the plane or along the surface
        /// (STAR-CCM+: vector projection "tangential").
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        projected: bool,
        /// Every arrow the same length, showing direction only; the colour shows the size.
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        uniform: bool,
    },
    /// The cells where a field lies between `min` and `max` ("Threshold").
    Threshold { field: FieldRef, min: f64, max: f64 },
    /// Paths that follow a vector field along surfaces ("Constrained streamlines"): the part
    /// of the field that runs along the surface, read just off a wall (where the flow itself
    /// stands still) or on a derived part. On a hull they show the near-wall flow, like an oil
    /// film; on a section plane, the flow in that plane.
    SurfaceStreamlines {
        #[serde(default = "velocity")]
        field: String,
        /// Walls, patches or derived parts by name; empty = every wall.
        #[serde(default)]
        on: Vec<String>,
        /// About this many paths, seeded evenly over the surfaces by area.
        count: u32,
        #[serde(default)]
        direction: StreamDirection,
        /// Longest path, m; 0 = automatic (the size of the surfaces).
        #[serde(default)]
        max_length: f64,
    },
    /// The paths of the run's particles ("Particle tracks"; STAR-CCM+: track displayer), and in
    /// a transient run the parcels in the flow now as small crosses. Colour them by "Particle
    /// velocity", "Particle diameter" or "Residence time", or by a flow field.
    ParticleTracks {
        /// Only the particles of these injectors (empty: all).
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        injectors: Vec<String>,
        /// Draw the paths.
        #[serde(default = "yes")]
        tracks: bool,
        /// Draw the parcels in the flow now (transient runs).
        #[serde(default = "yes")]
        parcels: bool,
    },
    /// A 3D model from a file, drawn as it is, for show only: it takes no part in the
    /// simulation, so it can be more detailed than the geometry the flow was solved around (a
    /// ship with its superstructure, a car with its wheels, Santa with his sleigh). Wavefront
    /// OBJ files keep their materials' colours (`.mtl`: `Kd`, and `Ke` for a glow); STL files
    /// and faces without a material take the displayer's colour.
    Model {
        /// The model's file; relative paths are taken from the case file's folder.
        path: std::path::PathBuf,
        /// Where the model sits: scaled, turned and moved from its file's frame.
        #[serde(default, skip_serializing_if = "Placement::is_identity")]
        placement: Placement,
    },
}

/// Where a model from a file sits in the case's frame: its file's coordinates are scaled by
/// `scale`, turned by `rotate` (degrees about X, then Y, then Z) and moved by `translate` (m).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Placement {
    #[serde(default = "one")]
    pub scale: f64,
    #[serde(default)]
    pub rotate: [f64; 3],
    #[serde(default)]
    pub translate: [f64; 3],
}

impl Default for Placement {
    fn default() -> Self {
        Placement { scale: 1.0, rotate: [0.0; 3], translate: [0.0; 3] }
    }
}

impl Placement {
    pub fn is_identity(&self) -> bool {
        *self == Placement::default()
    }

    /// A point of the file's frame in the case's frame.
    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let s = if self.scale.is_finite() && self.scale > 0.0 { self.scale } else { 1.0 };
        let q = self.turn(p.map(|v| v * s));
        [q[0] + self.translate[0], q[1] + self.translate[1], q[2] + self.translate[2]]
    }

    /// A direction (a normal) of the file's frame in the case's frame.
    pub fn turn(&self, p: [f64; 3]) -> [f64; 3] {
        let mut q = p;
        for (axis, deg) in self.rotate.iter().enumerate() {
            if *deg == 0.0 {
                continue;
            }
            let (s, c) = deg.to_radians().sin_cos();
            let (i, j) = [(1, 2), (2, 0), (0, 1)][axis];
            let (a, b) = (q[i], q[j]);
            q[i] = c * a - s * b;
            q[j] = s * a + c * b;
        }
        q
    }
}

impl Shape {
    /// Plain name for the tree and menus.
    pub fn label(&self) -> &'static str {
        match self {
            Shape::Surfaces { .. } => "Surfaces",
            Shape::Section { .. } => "Section plane",
            Shape::Isosurface { .. } => "Isosurface",
            Shape::Streamlines { .. } => "Streamlines",
            Shape::Vectors { .. } => "Vectors",
            Shape::Threshold { .. } => "Threshold cells",
            Shape::SurfaceStreamlines { .. } => "Constrained streamlines",
            Shape::Model { .. } => "3D model (display only)",
            Shape::ParticleTracks { .. } => "Particle tracks",
        }
    }
}

/// Where vector arrows sit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum VectorSites {
    /// On a section plane.
    Section { origin: [f64; 3], normal: [f64; 3] },
    /// On boundary surfaces or derived parts (empty = every wall); for wall shear stress, say.
    Surfaces {
        #[serde(default)]
        names: Vec<String>,
    },
}

/// Where streamlines start.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Seeds {
    /// Evenly spaced on a line ("Line seed").
    Line { from: [f64; 3], to: [f64; 3], count: u32 },
    /// A square grid of `count` × `count` points, `size` m wide, on a plane ("Plane seed").
    Plane { origin: [f64; 3], normal: [f64; 3], size: f64, count: u32 },
    /// `count` points spread evenly in a sphere ("Point seed").
    Sphere { centre: [f64; 3], radius: f64, count: u32 },
    /// About `count` points on boundary surfaces (empty = every wall), just off the wall, or
    /// on derived parts ("Part seed").
    Surfaces {
        #[serde(default)]
        names: Vec<String>,
        count: u32,
    },
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum StreamDirection {
    /// Upstream and downstream of each seed.
    #[default]
    Both,
    /// Downstream only.
    Forward,
    /// Upstream only.
    Backward,
}

/// How a displayer is coloured.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ColorBy {
    /// One colour, red, green, blue from 0 to 1.
    Solid { rgb: [f32; 3] },
    /// The value of a field through a colour map ("Scalar displayer").
    Field {
        field: FieldRef,
        #[serde(default)]
        scale: ColorScaleSpec,
    },
}

impl Default for ColorBy {
    fn default() -> Self {
        ColorBy::Solid { rgb: [0.75, 0.75, 0.78] }
    }
}

/// A field and which part of it to use: a scalar itself, a vector's magnitude or one component, a
/// tensor's component or invariant.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FieldRef {
    pub name: String,
    #[serde(default)]
    pub component: Component,
}

impl FieldRef {
    pub fn new(name: impl Into<String>) -> FieldRef {
        FieldRef { name: name.into(), component: Component::Magnitude }
    }

    pub fn component(name: impl Into<String>, component: Component) -> FieldRef {
        FieldRef { name: name.into(), component }
    }

    /// "Velocity", "Velocity: x", "Velocity gradient: xy".
    pub fn label(&self) -> String {
        match self.component.suffix() {
            None => self.name.clone(),
            Some(s) => format!("{}: {s}", self.name),
        }
    }

    /// Whether it is a temperature of FluidCraft's own. Those count from absolute zero, so in °C they
    /// are 273.15 less than in kelvin; a field of yours in kelvin may be a difference of two, which is
    /// as much in both.
    pub fn is_temperature(&self) -> bool {
        matches!(
            self.name.as_str(),
            "Temperature"
                | "Wall temperature"
                | "Total temperature"
                | "Film temperature"
                | "Film surface temperature"
                | "Droplet temperature"
                | "Operative temperature"
                | "Mean radiant temperature"
        )
    }
}

/// Part of a field. `Magnitude` is the value of a scalar, the length of a vector and the Frobenius
/// norm of a tensor.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Component {
    #[default]
    Magnitude,
    X,
    Y,
    Z,
    Xx,
    Xy,
    Xz,
    Yx,
    Yy,
    Yz,
    Zx,
    Zy,
    Zz,
    /// Sum of the diagonal of a tensor.
    Trace,
    Determinant,
}

impl Component {
    pub const VECTOR: [Component; 4] = [Component::Magnitude, Component::X, Component::Y, Component::Z];
    pub const TENSOR: [Component; 12] = [
        Component::Magnitude,
        Component::Xx,
        Component::Xy,
        Component::Xz,
        Component::Yx,
        Component::Yy,
        Component::Yz,
        Component::Zx,
        Component::Zy,
        Component::Zz,
        Component::Trace,
        Component::Determinant,
    ];

    /// Index of a vector component (0, 1, 2).
    pub fn vector_index(self) -> Option<usize> {
        match self {
            Component::X => Some(0),
            Component::Y => Some(1),
            Component::Z => Some(2),
            _ => None,
        }
    }

    /// Index of a tensor component, row-major (xx = 0, xy = 1, ..., zz = 8).
    pub fn tensor_index(self) -> Option<usize> {
        use Component::*;
        [Xx, Xy, Xz, Yx, Yy, Yz, Zx, Zy, Zz].iter().position(|c| *c == self)
    }

    /// Text after the field name; None for `Magnitude` (a scalar, or "the size of it").
    pub fn suffix(self) -> Option<&'static str> {
        use Component::*;
        Some(match self {
            Magnitude => return None,
            X => "x",
            Y => "y",
            Z => "z",
            Xx => "xx",
            Xy => "xy",
            Xz => "xz",
            Yx => "yx",
            Yy => "yy",
            Yz => "yz",
            Zx => "zx",
            Zy => "zy",
            Zz => "zz",
            Trace => "trace",
            Determinant => "determinant",
        })
    }
}

/// How values become colours.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ColorScaleSpec {
    #[serde(default)]
    pub map: Colormap,
    #[serde(default)]
    pub range: RangeSpec,
    /// Distinct colour bands instead of a smooth gradient; 0 = smooth.
    #[serde(default)]
    pub levels: u32,
    /// Logarithmic scale (positive values only).
    #[serde(default)]
    pub log: bool,
    /// Run the colours the other way.
    #[serde(default)]
    pub reversed: bool,
    /// The colour bar's title; empty = the field's name and component.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub title: String,
    /// The unit the colour bar and a value under the pointer are read in, of the field's own kind (°C
    /// for a temperature, km/h for a speed); empty = the preferred one (Settings > Units). The range
    /// stays in SI units.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub unit: String,
    /// About how many numbers the colour bar shows; 0 = as many as fit.
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub labels: u32,
    /// Colour by the field but draw no colour bar (e.g. when another displayer's bar says it).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub hide_bar: bool,
    /// Thin dark lines where the value crosses each band edge (STAR-CCM+ contour style
    /// "smooth + lines"); with smooth colours, ten steps.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub contour_lines: bool,
    /// Smooth colours interpolated between cells, or each cell's own value (exact).
    #[serde(default, skip_serializing_if = "Fill::is_smooth")]
    pub fill: Fill,
    /// Which way the colour bar runs; none = as the view puts it (along the bottom edge of the
    /// 3D view, in a column at the end of a saved picture's rows).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub orientation: Option<BarOrientation>,
    /// Where the bar's middle sits as fractions of the picture, measured from its first pixel
    /// (as an annotation's); none = in the place the view gives it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anchor: Option<[f32; 2]>,
    /// How the numbers along the bar are written.
    #[serde(default, skip_serializing_if = "NumberFormat::is_auto")]
    pub format: NumberFormat,
}

/// Which way a colour bar runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BarOrientation {
    /// Values run along the picture's width.
    Horizontal,
    /// Values run along the picture's height, the smallest at the last row.
    Vertical,
}

/// How the numbers of a colour bar are written.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum NumberFormat {
    /// Plain numbers, or powers of ten for very large and small ones.
    #[default]
    Auto,
    /// This many decimals: Fixed(2) gives 12.35.
    Fixed(u8),
    /// A power of ten with this many decimals: Scientific(2) gives 1.23e1.
    Scientific(u8),
}

impl NumberFormat {
    pub fn is_auto(&self) -> bool {
        *self == NumberFormat::Auto
    }

    /// `v` written this way; None for Auto (the caller's own plain writing).
    pub fn write(&self, v: f64) -> Option<String> {
        match *self {
            NumberFormat::Auto => None,
            NumberFormat::Fixed(n) => Some(format!("{v:.*}", n.min(12) as usize)),
            NumberFormat::Scientific(n) => Some(format!("{v:.*e}", n.min(12) as usize)),
        }
    }
}

/// One colour of a custom colour map: its place along the map (0 the start, 1 the end) and its
/// colour, red, green, blue from 0 to 1. Colours between two are blended.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ColorStop {
    pub at: f32,
    pub rgb: [f32; 3],
}

/// Read a custom colour map from CSV text: a row per colour, "value, R, G, B", the value any number
/// (the smallest becomes the map's start and the largest its end) and the colour from 0 to 1 or
/// from 0 to 255 (when a number is above 1). A header row, blank rows and `#` comments are left out.
/// Err says what is wrong.
pub fn colormap_from_csv(text: &str) -> Result<Vec<ColorStop>, String> {
    let mut rows: Vec<[f64; 4]> = vec![];
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cells: Vec<&str> = line.split([',', ';', '\t']).map(str::trim).filter(|c| !c.is_empty()).collect();
        let nums: Vec<f64> = cells.iter().filter_map(|c| c.parse::<f64>().ok()).collect();
        if nums.len() < cells.len() && rows.is_empty() {
            continue; // a header
        }
        if nums.len() != 4 || cells.len() != 4 || nums.iter().any(|v| !v.is_finite()) {
            return Err(format!("row {}: give value, R, G, B (four numbers), not \"{line}\"", i + 1));
        }
        rows.push([nums[0], nums[1], nums[2], nums[3]]);
    }
    if rows.len() < 2 {
        return Err("a colour map needs at least two rows of value, R, G, B".into());
    }
    let (lo, hi) = rows.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), r| (l.min(r[0]), h.max(r[0])));
    if hi <= lo {
        return Err("the values of the rows must differ".into());
    }
    let big = rows.iter().any(|r| r[1..].iter().any(|v| *v > 1.0));
    let k = if big { 255.0 } else { 1.0 };
    rows.sort_by(|a, b| a[0].total_cmp(&b[0]));
    Ok(rows.iter().map(|r| ColorStop { at: ((r[0] - lo) / (hi - lo)) as f32, rgb: [r[1], r[2], r[3]].map(|v| (v / k).clamp(0.0, 1.0) as f32) }).collect())
}

/// How surfaces are filled with colour (STAR-CCM+: a scalar displayer's fill mode).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Fill {
    /// The cell values carried to the cell corners and blended across each triangle: a smooth
    /// picture, the way results are usually shown.
    #[default]
    Smooth,
    /// Each piece of a cell in the cell's own colour: exactly the values the solver holds, and
    /// the cells show.
    CellValues,
}

impl Fill {
    pub fn is_smooth(&self) -> bool {
        *self == Fill::Smooth
    }

    pub fn label(&self) -> &'static str {
        match self {
            Fill::Smooth => "Smooth",
            Fill::CellValues => "Cell values",
        }
    }
}

/// Colour maps. `BlueRed` is the usual CFD rainbow (STAR-CCM+'s default "blue-red").
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Colormap {
    #[default]
    BlueRed,
    /// Blue, white, red: for values around a middle, such as pressure coefficient.
    CoolWarm,
    /// Perceptually even, readable in grey and by colour-blind readers.
    Viridis,
    Plasma,
    Grayscale,
    /// Your own: colours at places along the map (from a CSV file, [`colormap_from_csv`]).
    Custom(Vec<ColorStop>),
}

impl Colormap {
    /// The ready-made maps (a custom one comes from a file).
    pub const ALL: [Colormap; 5] = [Colormap::BlueRed, Colormap::CoolWarm, Colormap::Viridis, Colormap::Plasma, Colormap::Grayscale];

    pub fn label(&self) -> &'static str {
        match self {
            Colormap::BlueRed => "Blue-red (rainbow)",
            Colormap::CoolWarm => "Cool-warm (diverging)",
            Colormap::Viridis => "Viridis",
            Colormap::Plasma => "Plasma",
            Colormap::Grayscale => "Grayscale",
            Colormap::Custom(_) => "Custom (from a file)",
        }
    }
}

/// Which values the colour map spans.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RangeSpec {
    /// Smallest to largest value in the whole solution.
    #[default]
    Auto,
    /// Smallest to largest value on what this displayer draws.
    Visible,
    Fixed {
        min: f64,
        max: f64,
    },
}

/// Where the camera looks from when a scene opens. "Front" looks downstream at the front of the
/// part, from upstream (−x) towards +x, with z up.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum View {
    /// From front-left and above.
    #[default]
    Iso,
    Front,
    Back,
    Left,
    Right,
    Top,
    Bottom,
    /// Camera at `eye` looking at `target`, `up` upwards; m.
    Custom {
        eye: [f64; 3],
        target: [f64; 3],
        up: [f64; 3],
    },
}

/// A camera saved under a name, for any field scene to look from ("Named view"; STAR-CCM+: saved
/// views). Applying it sets the scene's view.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct NamedView {
    pub name: String,
    pub camera: View,
}

impl Named for NamedView {
    fn name(&self) -> &str {
        &self.name
    }

    fn set_name(&mut self, name: String) {
        self.name = name;
    }
}

/// A shape made once and used by any displayer of any scene: scalars and arrows are drawn on
/// it, streamlines seeded from it ("Derived part" in STAR-CCM+, "Surface" in Fluent). A scene
/// names it where it names a boundary.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DerivedPart {
    pub name: String,
    pub shape: PartShape,
    /// The folder ("group") it is drawn in under its tree folder; none: directly in the folder.
    /// Groups only organise the tree and never change a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
}

impl DerivedPart {
    pub fn new(name: impl Into<String>, shape: PartShape) -> DerivedPart {
        DerivedPart { name: name.into(), shape, group: None }
    }

    /// The field the part is made from (isosurfaces, thresholds).
    pub fn field(&self) -> Option<&FieldRef> {
        match &self.shape {
            PartShape::Isosurface { field, .. } | PartShape::Threshold { field, .. } => Some(field),
            _ => None,
        }
    }

    /// Follow a field (a field function) that was renamed.
    pub fn rename_field(&mut self, old: &str, new: &str) {
        if let PartShape::Isosurface { field, .. } | PartShape::Threshold { field, .. } = &mut self.shape {
            if field.name == old {
                field.name = new.to_string();
            }
        }
    }
}

/// What a derived part is. Planes, isosurfaces, thresholds, spheres, boxes and cylinders are
/// cut out of the mesh cell by cell, so they follow its resolution and end where the flow ends;
/// a surface from a file keeps its own triangles; lines and points read values where they are.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PartShape {
    /// A flat cut through the whole domain ("Section plane"), or several parallel cuts
    /// (`repeat`), each moved along the normal by its offset.
    Plane {
        origin: [f64; 3],
        normal: [f64; 3],
        #[serde(default, skip_serializing_if = "Repeat::is_single")]
        repeat: Repeat,
    },
    /// Where a field has one value ("Isosurface"), or several (`repeat`: offsets added to
    /// `value`, as STAR-CCM+'s multiple isosurfaces).
    Isosurface {
        field: FieldRef,
        value: f64,
        #[serde(default, skip_serializing_if = "Repeat::is_single")]
        repeat: Repeat,
        /// Rounds of geometry smoothing (see `Displayer::smooth_geometry`); 0 = none.
        #[serde(default, skip_serializing_if = "is_zero_u32")]
        smooth_geometry: u32,
    },
    /// The cells where a field lies between `min` and `max` ("Threshold"), or above, below or
    /// outside them (`mode`).
    Threshold {
        field: FieldRef,
        min: f64,
        max: f64,
        #[serde(default, skip_serializing_if = "ThresholdMode::is_between")]
        mode: ThresholdMode,
    },
    /// A finite, evenly sampled rectangle ("Presentation grid" in STAR-CCM+, a bounded plane with
    /// sample points in Fluent): corner `origin`, sides `u` and `v` (m, from the corner), and
    /// `resolution` points along `u` and along `v`. Values are read at every grid point, so the
    /// picture has the same detail everywhere, whatever the mesh under it.
    Grid { origin: [f64; 3], u: [f64; 3], v: [f64; 3], resolution: [u32; 2] },
    /// The surface of a ball.
    Sphere { centre: [f64; 3], radius: f64 },
    /// The surface of a box with sides along x, y and z, from corner `min` to corner `max`.
    #[serde(rename = "box")]
    Cuboid { min: [f64; 3], max: [f64; 3] },
    /// The surface of a box turned about the vertical: `size` long, wide and high about `centre`, its length
    /// `turn` degrees from x towards y.
    TurnedBox { centre: [f64; 3], size: [f64; 3], turn: f64 },
    /// The surface of a round cylinder (with its ends) from the centre of one end to the other.
    Cylinder { from: [f64; 3], to: [f64; 3], radius: f64 },
    /// A straight line from `from` to `to` ("Line probe"): values along it can be plotted.
    Line {
        from: [f64; 3],
        to: [f64; 3],
        /// Points along it; 0 = automatic (200).
        #[serde(default)]
        points: u32,
    },
    /// One point ("Point probe").
    Point { at: [f64; 3] },
    /// Any shape: a surface read from an STL file, in metres times `scale`.
    Stl {
        path: std::path::PathBuf,
        #[serde(default = "one")]
        scale: f64,
    },
}

impl PartShape {
    /// Plain name for the tree and menus.
    pub fn label(&self) -> &'static str {
        match self {
            PartShape::Plane { .. } => "Plane section",
            PartShape::Isosurface { .. } => "Isosurface",
            PartShape::Threshold { .. } => "Threshold",
            PartShape::Grid { .. } => "Sample grid",
            PartShape::Sphere { .. } => "Sphere",
            PartShape::Cuboid { .. } => "Box",
            PartShape::TurnedBox { .. } => "Turned box",
            PartShape::Cylinder { .. } => "Cylinder",
            PartShape::Line { .. } => "Line probe",
            PartShape::Point { .. } => "Point probe",
            PartShape::Stl { .. } => "Surface from file",
        }
    }

    /// Whether the part is a surface (scalars and arrows can be drawn on it, seeds spread on it).
    pub fn is_surface(&self) -> bool {
        !matches!(self, PartShape::Line { .. } | PartShape::Point { .. })
    }

    /// The part with the case on a turntable: turned `degrees` about the vertical through the origin, x towards y.
    /// What follows the solution, and a surface from a file, stay as they are.
    pub fn turned(&self, degrees: f64) -> PartShape {
        let by = |v: [f64; 3]| crate::setup::turned_by(v, degrees);
        match self.clone() {
            PartShape::Plane { origin, normal, repeat } => PartShape::Plane { origin: by(origin), normal: by(normal), repeat },
            PartShape::Grid { origin, u, v, resolution } => PartShape::Grid { origin: by(origin), u: by(u), v: by(v), resolution },
            PartShape::Sphere { centre, radius } => PartShape::Sphere { centre: by(centre), radius },
            PartShape::Cuboid { min, max } => match (crate::setup::ZoneShape::Box { min, max }).turned(degrees) {
                crate::setup::ZoneShape::TurnedBox { centre, size, turn } => PartShape::TurnedBox { centre, size, turn },
                b => {
                    let (min, max) = b.bounds();
                    PartShape::Cuboid { min, max }
                }
            },
            PartShape::TurnedBox { centre, size, turn } => PartShape::TurnedBox { centre: by(centre), size, turn: (turn + degrees).rem_euclid(360.0) },
            PartShape::Cylinder { from, to, radius } => PartShape::Cylinder { from: by(from), to: by(to), radius },
            PartShape::Line { from, to, points } => PartShape::Line { from: by(from), to: by(to), points },
            PartShape::Point { at } => PartShape::Point { at: by(at) },
            p @ (PartShape::Isosurface { .. } | PartShape::Threshold { .. } | PartShape::Stl { .. }) => p,
        }
    }

    /// Whether the part is a solid shape, whose surface closes round a volume: a box, a sphere, a cylinder.
    pub fn is_solid(&self) -> bool {
        matches!(self, PartShape::Cuboid { .. } | PartShape::TurnedBox { .. } | PartShape::Sphere { .. } | PartShape::Cylinder { .. })
    }
}

impl Named for DerivedPart {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, name: String) {
        self.name = name;
    }
}

/// Copies of a plane along its normal ("Section mode" in STAR-CCM+): one plane, `count` planes
/// spread evenly from offset `first` to `last`, `count` planes `step` apart from `start`, or a
/// list of offsets. Offsets are in metres along the plane's normal, from its origin.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Repeat {
    #[default]
    Single,
    Range {
        count: u32,
        first: f64,
        last: f64,
    },
    Delta {
        count: u32,
        start: f64,
        step: f64,
    },
    List {
        offsets: Vec<f64>,
    },
}

impl Repeat {
    /// Most copies made, so a slip of the keyboard does not cut the mesh ten thousand times.
    pub const MAX: usize = 200;

    pub fn is_single(&self) -> bool {
        *self == Repeat::Single
    }

    /// The offsets along the normal, m (one 0 for a single plane).
    pub fn offsets(&self) -> Vec<f64> {
        let mut v: Vec<f64> = match self {
            Repeat::Single => vec![0.0],
            Repeat::Range { count, first, last } => match *count {
                0 => vec![],
                1 => vec![*first],
                n => (0..n).map(|i| first + (last - first) * i as f64 / (n - 1) as f64).collect(),
            },
            Repeat::Delta { count, start, step } => (0..*count).map(|i| start + step * i as f64).collect(),
            Repeat::List { offsets } => offsets.clone(),
        };
        v.retain(|x| x.is_finite());
        v.truncate(Repeat::MAX);
        v
    }

    pub fn label(&self) -> &'static str {
        match self {
            Repeat::Single => "One plane",
            Repeat::Range { .. } => "Planes from … to …",
            Repeat::Delta { .. } => "Planes at a fixed spacing",
            Repeat::List { .. } => "Planes at listed offsets",
        }
    }
}

/// Which cells a threshold keeps.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ThresholdMode {
    /// From `min` to `max`.
    #[default]
    Between,
    /// Above `max`.
    Above,
    /// Below `min`.
    Below,
    /// Below `min` or above `max`.
    Outside,
}

impl ThresholdMode {
    pub const ALL: [ThresholdMode; 4] = [ThresholdMode::Between, ThresholdMode::Above, ThresholdMode::Below, ThresholdMode::Outside];

    pub fn is_between(&self) -> bool {
        *self == ThresholdMode::Between
    }

    pub fn label(self) -> &'static str {
        match self {
            ThresholdMode::Between => "between min and max",
            ThresholdMode::Above => "above max",
            ThresholdMode::Below => "below min",
            ThresholdMode::Outside => "outside min to max",
        }
    }

    /// The value ranges kept, each from-to.
    pub fn ranges(self, min: f64, max: f64) -> Vec<(f64, f64)> {
        match self {
            ThresholdMode::Between => vec![(min, max)],
            ThresholdMode::Above => vec![(max, f64::INFINITY)],
            ThresholdMode::Below => vec![(f64::NEG_INFINITY, min)],
            ThresholdMode::Outside => vec![(f64::NEG_INFINITY, min), (max, f64::INFINITY)],
        }
    }
}

/// A field made from others by an expression ("Field function" in STAR-CCM+, "Custom field
/// function" in Fluent), e.g. `mag($Velocity) / 10` or `$Pressure / (0.5 * 1.2 * 20^2)`. Fields are
/// written `$Name` or `${Name with spaces}`; see `fluidcraft_post::expr` for the functions.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FieldFunction {
    pub name: String,
    pub expression: String,
    /// Unit shown on colour bars; free text.
    #[serde(default)]
    pub unit: String,
}

impl FieldFunction {
    pub fn new(name: impl Into<String>, expression: impl Into<String>) -> FieldFunction {
        FieldFunction { name: name.into(), expression: expression.into(), unit: String::new() }
    }

    /// Follow a field that was renamed: `$old` and `${old}` in the expression become `new`.
    pub fn rename_reference(&mut self, old: &str, new: &str) {
        self.expression = rename_in_expression(&self.expression, old, new);
    }

    /// The fields its expression reads (`$Name`, `${Name with spaces}`), each once, in order.
    pub fn references(&self) -> Vec<String> {
        expression_references(&self.expression)
    }
}

/// The fields expression `e` reads (`$Name`, `${Name with spaces}`), each once, in order.
pub fn expression_references(e: &str) -> Vec<String> {
    let word = |c: char| c.is_alphanumeric() || c == '_';
    let mut v: Vec<String> = vec![];
    let mut rest = e;
    while let Some(i) = rest.find('$') {
        let after = &rest[i + 1..];
        let (name, len) = if let Some(braced) = after.strip_prefix('{') {
            match braced.find('}') {
                Some(j) => (&braced[..j], j + 2),
                None => (braced, braced.len() + 1),
            }
        } else {
            let j = after.find(|c: char| !word(c)).unwrap_or(after.len());
            (&after[..j], j)
        };
        if !name.is_empty() && !v.iter().any(|n| n == name) {
            v.push(name.to_string());
        }
        rest = &after[len..];
    }
    v
}

/// An expression with its references to field `old` (`$old` or `${old}`) pointing at `new`
/// instead, written `${new}` when `new` is not a single word.
pub fn rename_in_expression(e: &str, old: &str, new: &str) -> String {
    let word = |c: char| c.is_alphanumeric() || c == '_';
    let new_ref = if !new.is_empty() && new.chars().all(word) { format!("${new}") } else { format!("${{{new}}}") };
    let mut out = String::with_capacity(e.len());
    let mut rest = e;
    while let Some(i) = rest.find('$') {
        out.push_str(&rest[..i]);
        let after = &rest[i + 1..];
        let (name, len) = if let Some(braced) = after.strip_prefix('{') {
            match braced.find('}') {
                Some(j) => (&braced[..j], j + 2),
                None => (braced, braced.len() + 1),
            }
        } else {
            let j = after.find(|c: char| !word(c)).unwrap_or(after.len());
            (&after[..j], j)
        };
        if name == old {
            out.push_str(&new_ref);
        } else {
            out.push_str(&rest[i..i + 1 + len]);
        }
        rest = &after[len..];
    }
    out.push_str(rest);
    out
}

impl Named for FieldFunction {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, name: String) {
        self.name = name;
    }
}

impl Named for Displayer {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, name: String) {
        self.name = name;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_derived_part_turns_with_the_case() {
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12);
        let half = 0.5f64;
        let long = 0.75f64.sqrt();
        let PartShape::Plane { origin, normal, repeat } = (PartShape::Plane { origin: [2.0, 0.0, 1.0], normal: [0.0, 1.0, 0.0], repeat: Repeat::Single }).turned(30.0) else { panic!() };
        assert!(near(origin, [2.0 * long, 1.0, 1.0]) && near(normal, [-half, long, 0.0]) && repeat == Repeat::Single);
        let PartShape::Line { from, to, points: 5 } = (PartShape::Line { from: [0.0; 3], to: [0.0, 2.0, 3.0], points: 5 }).turned(30.0) else { panic!() };
        assert!(near(from, [0.0; 3]) && near(to, [-1.0, 2.0 * long, 3.0]));
        // a box is a box at a right angle, and a turned one at a slant
        let b = PartShape::Cuboid { min: [1.0, 2.0, 0.0], max: [3.0, 3.0, 1.0] };
        assert_eq!(b.turned(90.0), PartShape::Cuboid { min: [-3.0, 1.0, 0.0], max: [-2.0, 3.0, 1.0] });
        let t = b.turned(30.0);
        assert!(matches!(t, PartShape::TurnedBox { size: [2.0, 1.0, 1.0], turn: 30.0, .. }), "{t:?}");
        let PartShape::TurnedBox { centre, turn, .. } = t.turned(-30.0) else { panic!() };
        assert!(near(centre, [2.0, 2.5, 0.5]) && turn == 0.0);
        // what follows the solution has no place of its own
        let q = PartShape::Isosurface { field: FieldRef::new("Q"), value: 1.0, repeat: Repeat::Single, smooth_geometry: 0 };
        assert_eq!(q.turned(30.0), q);
        assert!(b.is_solid() && t.is_solid() && !q.is_solid());
    }

    #[test]
    fn renamed_fields_are_followed() {
        assert_eq!(rename_in_expression("mag($Speed) / ${Speed} + $Speedy - $Speed[0]", "Speed", "Flow speed"), "mag(${Flow speed}) / ${Flow speed} + $Speedy - ${Flow speed}[0]");
        assert_eq!(rename_in_expression("${Flow speed}*2", "Flow speed", "U"), "$U*2");
        assert_eq!(rename_in_expression("1 + $", "x", "y"), "1 + $", "a lone $ stays");
        assert_eq!(rename_in_expression("${open", "open", "shut"), "$shut", "an unclosed brace still names the field");
        let mut s = FieldScene::with(Displayer::new(
            "Vortices",
            Shape::Isosurface { field: FieldRef::new("Q"), value: 1.0 },
            ColorBy::Field { field: FieldRef::new("Q"), scale: ColorScaleSpec::default() },
        ));
        s.rename_field("Q", "Q-criterion (mine)");
        assert_eq!(s.fields(), vec!["Q-criterion (mine)"]);
    }

    #[test]
    fn the_new_scene_settings_round_trip_and_old_files_open() {
        let mut d = Displayer::new("Hull", Shape::Surfaces { names: vec![] }, ColorBy::Field { field: FieldRef::component("Velocity", Component::Y), scale: ColorScaleSpec::default() });
        d.mirror = Some(Mirror { normal: MirrorAxis::Y, at: 0.0 });
        d.clipped = false;
        if let ColorBy::Field { scale, .. } = &mut d.color {
            scale.orientation = Some(BarOrientation::Vertical);
            scale.anchor = Some([0.9, 0.5]);
            scale.format = NumberFormat::Fixed(2);
            scale.map = Colormap::Custom(vec![ColorStop { at: 0.0, rgb: [0.0, 0.0, 1.0] }, ColorStop { at: 1.0, rgb: [1.0, 0.0, 0.0] }]);
        }
        let mut f = FieldScene { displayers: vec![d], mirror_at_symmetry: true, picture: Some(PictureSpec { width: 3840, height: 2160, text_scale: Some(2.0), transparent: true }), ..Default::default() };
        f.clip = vec![ClipPlane::across(0, 0.25, true), ClipPlane { enabled: false, ..ClipPlane::across(2, 0.0, false) }];
        f.show_time_and_step(true);
        let j = serde_json::to_string(&f).unwrap();
        assert_eq!(serde_json::from_str::<FieldScene>(&j).unwrap(), f);
        let t = toml::to_string(&f).unwrap();
        assert_eq!(toml::from_str::<FieldScene>(&t).unwrap(), f);
        // a scene as written before them has none of them, and a plane or a displayer is on by default
        let old: FieldScene = serde_json::from_str(r#"{"displayers": [{"name": "A", "shape": {"type": "surfaces"}}], "annotations": [{"text": "Hi"}]}"#).unwrap();
        assert!(old.clip.is_empty() && old.picture.is_none() && !old.mirror_at_symmetry && !old.shows_time_and_step());
        assert!(old.displayers[0].clipped && old.displayers[0].mirror.is_none());
        assert_eq!(old.annotations[0], Annotation::new("Hi"));
        let plane: ClipPlane = serde_json::from_str(r#"{"point": [0, 0, 0], "normal": [1, 0, 0]}"#).unwrap();
        assert!(plane.enabled);
        // a colour map written as a name is still one
        let c: ColorScaleSpec = serde_json::from_str(r#"{"map": "viridis"}"#).unwrap();
        assert_eq!((c.map, c.orientation, c.anchor, c.format), (Colormap::Viridis, None, None, NumberFormat::Auto));
        // nothing of the new settings is written when they are not set
        let plain = serde_json::to_string(&FieldScene::default()).unwrap();
        assert!(!plain.contains("clip") && !plain.contains("picture") && !plain.contains("mirror"), "{plain}");
    }

    #[test]
    fn clip_planes_name_what_they_hide_and_measure_from_the_plane() {
        let p = ClipPlane::across(0, 0.0, true);
        assert_eq!(p.label(), "Hide X > 0");
        assert_eq!(ClipPlane::across(1, -0.25, false).label(), "Hide Y < -0.25");
        assert_eq!(p.axis_aligned(), Some((0, true)));
        assert_eq!(ClipPlane { normal: [1.0, 1.0, 0.0], ..p }.axis_aligned(), None);
        assert!(p.distance([1.0, 5.0, 5.0]) > 0.0 && p.distance([-1.0, 0.0, 0.0]) < 0.0);
        assert_eq!(ClipPlane { normal: [2.0, 0.0, 0.0], ..p }.distance([3.0, 0.0, 0.0]), 3.0, "a distance in metres whatever the normal's length");
        assert!(ClipPlane { normal: [0.0; 3], ..p }.distance([1.0; 3]).is_nan());
    }

    #[test]
    fn the_time_and_step_text_is_added_and_removed_once() {
        let mut f = FieldScene::default();
        f.annotations.push(Annotation::new("Mine"));
        assert!(!f.shows_time_and_step());
        f.show_time_and_step(true);
        f.show_time_and_step(true);
        assert_eq!(f.annotations.len(), 2);
        assert!(f.shows_time_and_step());
        f.show_time_and_step(false);
        assert_eq!((f.annotations.len(), f.shows_time_and_step()), (1, false));
        // it holds the placeholders the picture fills in
        assert!(TIME_AND_STEP.contains("{time}") && TIME_AND_STEP.contains("{step}"));
    }

    #[test]
    fn picture_specs_grow_the_text_with_the_picture() {
        let p = PictureSpec { width: 3840, height: 2160, ..Default::default() };
        assert_eq!(p.text_scale_for(1920.0), 2.0, "a 4K picture of a 1920 pixel view: twice the text");
        assert_eq!(PictureSpec { text_scale: Some(1.5), ..p }.text_scale_for(1920.0), 1.5);
        assert_eq!(p.text_scale_for(0.0), 1.0, "no screen to compare with");
        assert_eq!(PictureSpec { width: 100, ..p }.text_scale_for(4000.0), 0.25);
    }

    #[test]
    fn number_formats_write_numbers_their_way() {
        assert_eq!(NumberFormat::Auto.write(12.3456), None);
        assert_eq!(NumberFormat::Fixed(2).write(12.3456).as_deref(), Some("12.35"));
        assert_eq!(NumberFormat::Fixed(0).write(12.6).as_deref(), Some("13"));
        assert_eq!(NumberFormat::Scientific(2).write(12.3456).as_deref(), Some("1.23e1"));
    }

    #[test]
    fn colour_maps_are_read_from_csv() {
        let csv = "# my map\nvalue, R, G, B\n0, 0, 0, 1\n0.5, 1, 1, 1\n1, 1, 0, 0\n";
        let m = colormap_from_csv(csv).unwrap();
        assert_eq!(m.len(), 3);
        assert_eq!((m[0].at, m[1].at, m[2].at), (0.0, 0.5, 1.0));
        assert_eq!(m[2].rgb, [1.0, 0.0, 0.0]);
        // 0..255 colours and values in any range and order
        let m = colormap_from_csv("300;255;0;0\n100;0;0;255\n").unwrap();
        assert_eq!((m[0].at, m[0].rgb, m[1].at, m[1].rgb), (0.0, [0.0, 0.0, 1.0], 1.0, [1.0, 0.0, 0.0]));
        // what is wrong is said
        assert!(colormap_from_csv("1, 2, 3").unwrap_err().contains("row 1"));
        assert!(colormap_from_csv("1,0,0,0").unwrap_err().contains("at least two"));
        assert!(colormap_from_csv("1,0,0,0\n1,1,1,1").unwrap_err().contains("differ"));
        assert!(colormap_from_csv("a, b, c, d\n1,0,0,0\n2,1,1,1").is_ok());
    }

    #[test]
    fn named_views_keep_their_camera() {
        let v = NamedView { name: "Side".into(), camera: View::Custom { eye: [3.0, 0.0, 1.0], target: [0.0; 3], up: [0.0, 0.0, 1.0] } };
        let j = serde_json::to_string(&v).unwrap();
        assert_eq!(serde_json::from_str::<NamedView>(&j).unwrap(), v);
    }

    #[test]
    fn displayers_added_are_named_apart() {
        let hull = || Displayer::new("Hull", Shape::Surfaces { names: vec!["Hull/deck".into()] }, ColorBy::default());
        let mut f = FieldScene::default();
        assert_eq!((f.add_displayer(hull()), f.add_displayer(hull())), (0, 1));
        assert_eq!(f.add_displayer(Displayer { name: "Hull 2".into(), ..hull() }), 2);
        let names: Vec<&str> = f.displayers.iter().map(|d| d.name.as_str()).collect();
        assert_eq!(names, ["Hull", "Hull 2", "Hull 3"]);
        assert_eq!((Displayer::unique_name(&f.displayers, " "), Displayer::unique_name(&[], "7")), ("Displayer".to_string(), "7".to_string()));
    }

    #[test]
    fn a_scene_round_trips_through_json_and_toml() {
        let s = FieldScene {
            displayers: vec![
                Displayer::new("Part", Shape::Surfaces { names: vec![] }, ColorBy::Field { field: FieldRef::new("Pressure"), scale: ColorScaleSpec::default() }),
                Displayer::new(
                    "Mid plane",
                    Shape::Section { origin: [0.0; 3], normal: [0.0, 0.0, 1.0] },
                    ColorBy::Field {
                        field: FieldRef::component("Velocity", Component::X),
                        scale: ColorScaleSpec { range: RangeSpec::Fixed { min: 0.0, max: 2.0 }, ..Default::default() },
                    },
                ),
                Displayer::new(
                    "Streams",
                    Shape::Streamlines {
                        field: "Velocity".into(),
                        seeds: Seeds::Line { from: [-1.0, -0.5, 0.0], to: [-1.0, 0.5, 0.0], count: 20 },
                        direction: StreamDirection::Both,
                        max_length: 0.0,
                        step: 0.0,
                        max_steps: 0,
                    },
                    ColorBy::default(),
                ),
            ],
            ..FieldScene::default()
        };
        let j = serde_json::to_string(&s).unwrap();
        assert_eq!(serde_json::from_str::<FieldScene>(&j).unwrap(), s);
        assert_eq!(s.fields(), vec!["Pressure", "Velocity"]);
        // a bare scene with only displayers reads with the defaults
        let bare: FieldScene = serde_json::from_str(r#"{"displayers":[{"name":"p","shape":{"type":"surfaces"}}]}"#).unwrap();
        assert!(bare.outline && bare.axes && bare.displayers[0].visible);
        assert_eq!(bare.hardcopy, None);
        // pictures saved as it runs: only the interval is needed
        let with: FieldScene = toml::from_str("[hardcopy]\nevery = 0.5\nunit = \"sim_seconds\"\n").unwrap();
        let h = with.hardcopy.unwrap();
        assert_eq!((h.unit, h.width, h.height), (PictureUnit::SimSeconds, 1280, 720));
        assert_eq!(h.describe(), "every 0.5 s of simulated time, 1280 × 720");
        assert!(toml::to_string(&with).unwrap().contains("[hardcopy]"));
        assert!(!toml::to_string(&bare).unwrap().contains("hardcopy"));
        assert_eq!(bare.displayers[0].opacity, 1.0);
    }

    #[test]
    fn components_index_vectors_and_tensors() {
        assert_eq!(Component::Y.vector_index(), Some(1));
        assert_eq!(Component::Zx.tensor_index(), Some(6));
        assert_eq!(Component::Magnitude.tensor_index(), None);
        assert_eq!(FieldRef::component("Velocity gradient", Component::Xy).label(), "Velocity gradient: xy");
    }
}
