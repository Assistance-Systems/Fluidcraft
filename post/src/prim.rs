// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a scene becomes: triangles and lines in the global frame, with a position on a colour
//! scale (or one colour) per vertex. A renderer needs nothing else: it looks the scale position
//! up in the scale's colour map ([`crate::colormap::lut`]) and bands it when the scale has levels.

use crate::colormap;
use fluidcraft_case::scene::Colormap;
use fluidcraft_case::units::ShownAs;

/// Triangles, e.g. a section plane, a part surface or an isosurface.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TriSurface {
    pub positions: Vec<[f32; 3]>,
    /// One per vertex; empty = flat shading from the triangle.
    pub normals: Vec<[f32; 3]>,
    /// Three per triangle.
    pub indices: Vec<u32>,
    /// One per vertex: position on [`Drawing::scales`]`[scale]`, 0 at the scale's start and 1
    /// at its end (already through log and reversal). NaN = no value (drawn grey). Empty = `color`.
    pub values: Vec<f32>,
    pub scale: Option<usize>,
    /// Red, green, blue, opacity (0..1); the opacity also applies when coloured by values.
    pub color: [f32; 4],
}

/// Lines, e.g. streamlines, cell edges, outlines, arrows drawn as lines.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LineSet {
    pub positions: Vec<[f32; 3]>,
    /// Polyline `i` runs through `positions[strips[i] as usize .. strips[i + 1] as usize]`; the last
    /// entry is `positions.len()`. So n polylines have n + 1 entries.
    pub strips: Vec<u32>,
    /// One per vertex, as in [`TriSurface::values`]; empty = `color`.
    pub values: Vec<f32>,
    pub scale: Option<usize>,
    pub color: [f32; 4],
    /// Line width in screen pixels.
    pub width: f32,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Primitive {
    Triangles(TriSurface),
    Lines(LineSet),
}

/// A colour scale shown as a colour bar.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scale {
    /// e.g. "Velocity: x".
    pub title: String,
    /// The unit of the values, and of `min` and `max`.
    pub unit: String,
    /// The unit they are read in on the picture, when that is another.
    pub shown: Option<ShownAs>,
    pub map: Colormap,
    pub min: f64,
    pub max: f64,
    /// Distinct bands; 0 = smooth.
    pub levels: u32,
    pub log: bool,
    pub reversed: bool,
    /// About how many numbers the bar shows; 0 = as many as fit.
    pub labels: u32,
    /// The colours are used but no bar is drawn.
    pub hidden: bool,
    /// Which way the bar runs; none = as the renderer sets it.
    pub orientation: Option<fluidcraft_case::scene::BarOrientation>,
    /// Where the bar's middle sits, as fractions of the picture; none = where the renderer puts it.
    pub anchor: Option<[f32; 2]>,
    /// How the bar's numbers are written.
    pub format: fluidcraft_case::scene::NumberFormat,
}

impl Scale {
    /// About `target` round numbers along the bar, in the unit it is read in: where each lies (a value
    /// of the scale) and how it is written.
    pub fn numbers(&self, target: usize) -> Vec<(f64, String)> {
        let own = |v: f64| self.shown.as_ref().map_or(v, |s| s.si(v));
        let read = |v: f64| self.shown.as_ref().map_or(v, |s| s.of(v));
        colormap::ticks(read(self.min), read(self.max), target, self.log).into_iter().map(|v| (own(v), colormap::label_in(&self.format, v))).collect()
    }

    /// What stands over the bar: "Velocity: x (m/s)".
    pub fn heading(&self) -> String {
        let unit = self.shown.as_ref().map_or(&self.unit, |s| &s.unit).trim();
        if unit.is_empty() {
            self.title.clone()
        } else {
            format!("{} ({unit})", self.title)
        }
    }

    /// Position of `v` on this scale, 0..1, clamped; NaN for NaN (and for v < 0 on a log scale).
    /// Zero on a log scale lies below any minimum, so it takes the scale's start, as other values
    /// below the range do: a schlieren picture's still air shows in the lightest shade.
    pub fn position(&self, v: f64) -> f32 {
        if !v.is_finite() {
            return f32::NAN;
        }
        let t = if self.log {
            if v < 0.0 || self.min <= 0.0 || self.max <= 0.0 {
                return f32::NAN;
            }
            if v == 0.0 {
                0.0
            } else {
                (v.ln() - self.min.ln()) / (self.max.ln() - self.min.ln())
            }
        } else if self.max > self.min {
            (v - self.min) / (self.max - self.min)
        } else {
            0.5
        };
        let t = t.clamp(0.0, 1.0);
        (if self.reversed { 1.0 - t } else { t }) as f32
    }
}

/// Everything one scene draws.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Drawing {
    pub primitives: Vec<Primitive>,
    pub scales: Vec<Scale>,
    /// Bounding box of everything drawn (global frame), for fitting the camera.
    pub bounds: Option<([f32; 3], [f32; 3])>,
    /// Where a view preset starts when the body is hardly to be seen in all that is drawn: the box
    /// round it, with the flow near it (`PolyMesh::first_look`). None: at everything.
    pub focus: Option<([f32; 3], [f32; 3])>,
    /// Things the user should know, e.g. "no field \"Q-criterion\" in this solution".
    pub notes: Vec<String>,
    /// The scene's own background colour, if it has one.
    pub background: Option<[f32; 3]>,
    /// Text the scene places on the view.
    pub annotations: Vec<fluidcraft_case::scene::Annotation>,
    /// Which displayer of the scene drew each primitive (index into the scene's displayers), in
    /// step with `primitives`; None for what the scene adds itself (the outline). Empty when the
    /// drawing was not made from a scene. Exporters use it to give each displayer its own object
    /// and material.
    pub origins: Vec<Option<usize>>,
    /// The scene's own light, if it sets one.
    pub lighting: Option<fluidcraft_case::scene::Lighting>,
    /// The material of each primitive a 3D model's material coloured, in step with `primitives`
    /// (it may stop short: missing = none). Exporters give each its own material.
    pub materials: Vec<Option<crate::model::Material>>,
    /// What each primitive was drawn from, in step with `primitives` (it may stop short: missing
    /// = not known): for the hover probe and `scene.pick` ([`crate::pick::read`]).
    pub sources: Vec<Source>,
    /// The time, step, run, case and report values of the moment the drawing shows, for the text
    /// of annotations ([`crate::live::expand`]); None when not known.
    pub live: Option<crate::live::Live>,
}

/// What a primitive was drawn from: the field's values at its vertices before they went on the
/// colour scale (which clamps them to its range), and the surfaces its triangles belong to.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Source {
    /// One per vertex: the value of the field the primitive is coloured by, in the field's unit
    /// (NaN = none). Empty when it is drawn in one colour.
    pub values: Vec<f32>,
    /// The surfaces its triangles belong to, in order: (first triangle, name), the triangles up
    /// to the next entry belonging to that boundary ("Hull/deck"), part on a lattice or derived
    /// part. Empty when the drawing does not say (a section, an isosurface).
    pub surfaces: Vec<(u32, String)>,
}

impl Source {
    /// The surface triangle `tri` belongs to, when known.
    pub fn surface(&self, tri: usize) -> Option<&str> {
        let i = self.surfaces.partition_point(|(first, _)| *first as usize <= tri);
        i.checked_sub(1).map(|i| self.surfaces[i].1.as_str())
    }
}

impl Drawing {
    /// The light the scene is drawn with: its own, kept within 0..1, or the standard headlight.
    pub fn light(&self) -> fluidcraft_case::scene::Lighting {
        self.lighting.unwrap_or_default().clamped()
    }

    /// The scene's background as 8-bit RGBA, or `fallback`.
    pub fn background_or(&self, fallback: [u8; 4]) -> [u8; 4] {
        self.background.map_or(fallback, |c| [c[0], c[1], c[2], 1.0].map(|v| (v.clamp(0.0, 1.0) * 255.0).round() as u8))
    }
}

impl Drawing {
    /// The model material of primitive `i`, if a model's material coloured it.
    pub fn material(&self, i: usize) -> Option<&crate::model::Material> {
        self.materials.get(i).and_then(Option::as_ref)
    }

    /// Grow `bounds` by every vertex of the primitives.
    pub fn fit_bounds(&mut self) {
        let mut lo = [f32::INFINITY; 3];
        let mut hi = [f32::NEG_INFINITY; 3];
        for p in &self.primitives {
            let pts = match p {
                Primitive::Triangles(t) => &t.positions,
                Primitive::Lines(l) => &l.positions,
            };
            for q in pts {
                for k in 0..3 {
                    lo[k] = lo[k].min(q[k]);
                    hi[k] = hi[k].max(q[k]);
                }
            }
        }
        self.bounds = (lo[0] <= hi[0]).then_some((lo, hi));
    }

    pub fn triangles(&self) -> usize {
        self.primitives.iter().map(|p| if let Primitive::Triangles(t) = p { t.indices.len() / 3 } else { 0 }).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bar_is_numbered_in_the_unit_it_is_read_in() {
        use fluidcraft_case::units::in_unit;
        let written = |s: &Scale| s.numbers(5).into_iter().map(|n| n.1).collect::<Vec<_>>();
        let kelvin = Scale { title: "Temperature".into(), unit: "K".into(), min: 293.15, max: 333.15, ..Default::default() };
        assert_eq!((kelvin.heading().as_str(), written(&kelvin)), ("Temperature (K)", ["300", "310", "320", "330"].map(String::from).to_vec()));
        let warm = Scale { shown: in_unit("K", true, "°C").ok(), ..kelvin };
        assert_eq!((warm.heading().as_str(), written(&warm)), ("Temperature (°C)", ["20", "30", "40", "50", "60"].map(String::from).to_vec()));
        // each number stands where its value is
        let places: Vec<f32> = warm.numbers(5).iter().map(|n| warm.position(n.0)).collect();
        assert!(places.iter().zip([0.0, 0.25, 0.5, 0.75, 1.0]).all(|(a, b)| (a - b).abs() < 1e-6), "{places:?}");
        // a log scale counts factors of ten in its unit too
        let slow =
            Scale { title: "Velocity".into(), unit: "m/s".into(), shown: in_unit("m/s", false, "km/h").ok(), min: 1.0 / 3.6, max: 100.0 / 3.6, log: true, ..Default::default() };
        assert_eq!(written(&slow), ["1", "2", "5", "10", "20", "50", "100"].map(String::from).to_vec());
        assert_eq!(Scale { title: "Pressure coefficient".into(), ..Default::default() }.heading(), "Pressure coefficient");
    }

    #[test]
    fn scale_positions() {
        let mut s = Scale {
            title: "p".into(),
            unit: "Pa".into(),
            map: Colormap::BlueRed,
            min: 0.0,
            max: 10.0,
            levels: 0,
            log: false,
            reversed: false,
            labels: 0,
            hidden: false,
            ..Default::default()
        };
        assert_eq!(s.position(5.0), 0.5);
        assert_eq!(s.position(20.0), 1.0);
        assert!(s.position(f64::NAN).is_nan());
        s.reversed = true;
        assert_eq!(s.position(2.5), 0.75);
        s = Scale { log: true, min: 1.0, max: 100.0, reversed: false, ..s };
        assert!((s.position(10.0) - 0.5).abs() < 1e-6);
        assert!(s.position(-1.0).is_nan());
        // zero is below any minimum of a log scale: its start, or its end when reversed
        assert_eq!(s.position(0.0), 0.0);
        s.reversed = true;
        assert_eq!(s.position(0.0), 1.0);
    }
}
