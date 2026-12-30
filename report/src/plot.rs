// SPDX-License-Identifier: AGPL-3.0-or-later
//! Line plots: one layout, drawn as inline SVG for the HTML report (colours from CSS classes
//! `c0`…`c5`, so the report's light and dark themes both apply), as a standalone SVG file, or
//! as a PNG picture (the plot pictures agents get, and Studio's Save picture). The plot's style
//! ([`fluidcraft_case::plotstyle::PlotStyle`]: title, log axes, locked ranges, sliding window,
//! a second axis, each series' colour, width, dashes and markers) applies to all three, so a
//! plot looks the same wherever it is shown. Long histories are thinned to min/max per pixel
//! column, so a slamming peak is never lost to thinning.

use crate::html::esc;
use crate::model::{Plot, Series};
use fluidcraft_case::plotstyle::{auto_number, parse_colour, Axis, AxisStyle, NumberFormat};
use fluidcraft_post::raster::Image;

const W: f64 = 760.0;
const H: f64 = 300.0;
/// Fraction of a run's x range at the start left out of the y range (start-up transient).
pub const SKIP: f64 = 0.1;
/// Series colours of the light theme: the HTML report's `c0`…`c5`.
pub const PALETTE: [[u8; 3]; 10] = [
    [0x1f, 0x6f, 0xeb],
    [0xd1, 0x42, 0x0b],
    [0x1a, 0x7f, 0x37],
    [0x82, 0x50, 0xdf],
    [0xbf, 0x39, 0x89],
    [0x0a, 0x7f, 0x8c],
    // the curves from the seventh on: a plot with a curve for each surface of a part has more than six
    [0x9a, 0x67, 0x00],
    [0x6e, 0x77, 0x81],
    [0xa4, 0x0e, 0x26],
    [0x0a, 0x30, 0x69],
];
/// The same colours on a dark background.
pub const PALETTE_DARK: [[u8; 3]; 10] = [
    [0x58, 0xa6, 0xff],
    [0xff, 0x8a, 0x4c],
    [0x3f, 0xb9, 0x50],
    [0xbc, 0x8c, 0xff],
    [0xff, 0x7e, 0xb6],
    [0x39, 0xc5, 0xcf],
    [0xe3, 0xb3, 0x41],
    [0x9e, 0xa7, 0xb0],
    [0xff, 0x6a, 0x69],
    [0xa5, 0xd6, 0xff],
];
/// A series' line width when its style sets none, pixels.
pub const LINE_WIDTH: f64 = 1.6;
const BG: [u8; 3] = [0xff, 0xff, 0xff];
const GRID: [u8; 3] = [0xdf, 0xe2, 0xe5];
const MUTED: [u8; 3] = [0x5d, 0x66, 0x70];
const FG: [u8; 3] = [0x1d, 0x21, 0x25];

static CLIP_ID: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// "Nice" tick positions covering [lo, hi], about `n` of them.
pub fn ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    if !(lo.is_finite() && hi.is_finite()) || hi <= lo {
        return vec![lo];
    }
    let raw = (hi - lo) / n.max(1) as f64;
    let mag = 10f64.powf(raw.log10().floor());
    every([1.0, 2.0, 2.5, 5.0, 10.0].iter().map(|m| m * mag).find(|s| *s >= raw).unwrap_or(10.0 * mag), lo, hi)
}

/// `ticks` of an axis named `label`: one in degrees goes by parts of a turn, as a compass does (0, 45, 90, not 0, 50, 100).
pub fn ticks_along(label: &str, lo: f64, hi: f64, n: usize) -> Vec<f64> {
    let raw = (hi - lo) / n.max(1) as f64;
    match [10.0, 15.0, 30.0, 45.0, 90.0, 180.0, 360.0].into_iter().find(|step| step * 1.1 >= raw) {
        Some(step) if label.ends_with("[°]") && raw > 5.0 => every(step, lo, hi),
        _ => ticks(lo, hi, n),
    }
}

/// The whole numbers of `step` from `lo` to `hi`.
fn every(step: f64, lo: f64, hi: f64) -> Vec<f64> {
    let mut t = (lo / step).ceil() * step;
    let mut v = vec![];
    while t <= hi + step * 1e-9 {
        v.push(if t.abs() < step * 1e-9 { 0.0 } else { t });
        t += step;
    }
    v
}

/// Tick positions of a logarithmic axis over [lo, hi] (both above zero): the powers of ten, and
/// 2 and 5 times them when the range spans less than two decades.
pub fn log_ticks(lo: f64, hi: f64) -> Vec<f64> {
    if !(lo > 0.0 && hi > lo && hi.is_finite()) {
        return vec![];
    }
    let (a, b) = (lo.log10().floor() as i32, hi.log10().ceil() as i32);
    let few = hi.log10() - lo.log10() < 2.0;
    let mut v = vec![];
    for k in a..=b {
        for m in if few { &[1.0, 2.0, 5.0][..] } else { &[1.0][..] } {
            let t = m * 10f64.powi(k);
            if t >= lo * (1.0 - 1e-9) && t <= hi * (1.0 + 1e-9) {
                v.push(t);
            }
        }
    }
    v
}

/// A tick label as an axis writes it: in its number format or, where that is automatic, with as
/// many digits as tell the tick from the next, `step` away ("0.01125", not "0.0113"). An axis whose
/// largest number, `most`, is a million or more, or less than a thousandth, has powers of ten all
/// along it ("1.5e6"). A log axis has them below 0.01 and from 100 000 ("1e-4", "0.01", "1000").
pub fn tick_label(v: f64, step: f64, most: f64, a: &AxisStyle) -> String {
    if a.format != NumberFormat::Auto {
        return a.format.format(v);
    }
    if v == 0.0 {
        return "0".into();
    }
    let size = v.abs();
    // how far off the label may be, and whether it is written out
    let (off, plain) = if a.log { (1e-4 * size, (0.00999..99999.0).contains(&size)) } else { (0.01 * step, (1e-3..1e6).contains(&most)) };
    let digits = |n: usize| if plain { format!("{v:.n$}") } else { format!("{v:.n$e}") };
    (0..=12).map(digits).find(|s| s.parse::<f64>().is_ok_and(|s| (s - v).abs() <= off)).unwrap_or_else(|| auto_number(v))
}

/// The ticks `at` along an axis, each with its label.
pub fn labelled(at: Vec<f64>, a: &AxisStyle) -> Vec<(f64, String)> {
    let most = at.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    let step = at.windows(2).next().map_or(0.01 * most, |w| w[1] - w[0]);
    at.into_iter().map(|v| (v, tick_label(v, step, most, a))).collect()
}

/// Keep at most about `2 * cols` points: the first, the min and max of each column, the last.
pub fn thin(s: &Series, cols: usize) -> Vec<(f64, f64)> {
    thin_points(&points(s), cols)
}

fn points(s: &Series) -> Vec<(f64, f64)> {
    let n = s.x.len().min(s.y.len());
    (0..n).map(|i| (s.x[i], s.y[i])).filter(|(x, y)| x.is_finite() && y.is_finite()).collect()
}

fn thin_points(pts: &[(f64, f64)], cols: usize) -> Vec<(f64, f64)> {
    if pts.len() <= 2 * cols.max(1) {
        return pts.to_vec();
    }
    let per = pts.len().div_ceil(cols);
    let mut out = Vec::with_capacity(2 * cols + 2);
    for c in pts.chunks(per) {
        let lo = c.iter().enumerate().min_by(|a, b| a.1 .1.total_cmp(&b.1 .1)).unwrap().0;
        let hi = c.iter().enumerate().max_by(|a, b| a.1 .1.total_cmp(&b.1 .1)).unwrap().0;
        let (a, b) = (lo.min(hi), lo.max(hi));
        out.push(c[a]);
        if b != a {
            out.push(c[b]);
        }
    }
    if out.last() != pts.last() {
        out.push(*pts.last().unwrap());
    }
    out
}

fn range(v: impl Iterator<Item = f64>) -> Option<(f64, f64)> {
    v.filter(|x| x.is_finite()).fold(None, |r, x| Some(r.map_or((x, x), |(a, b): (f64, f64)| (a.min(x), b.max(x)))))
}

// ---------------------------------------------------------------- the style, resolved

/// A column heading with its unit, "Drag force [N]" ("[-]" for a number without one).
pub fn heading(name: &str, unit: &str) -> String {
    format!("{name} [{}]", if unit.is_empty() { "-" } else { unit })
}

/// How one series is drawn, its style resolved.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawn {
    pub axis: Axis,
    /// Its place in the palette, for its colour when it has none of its own.
    pub palette: usize,
    /// Its own colour.
    pub colour: Option<[u8; 3]>,
    pub width: f64,
    pub dashed: bool,
    pub markers: bool,
    pub visible: bool,
}

impl Drawn {
    /// Its colour on a light (or dark) background.
    pub fn rgb(&self, dark: bool) -> [u8; 3] {
        self.colour.unwrap_or(if dark { PALETTE_DARK } else { PALETTE }[self.palette % PALETTE.len()])
    }
}

/// How each series of `p` is drawn. A series without an axis of its own goes on the second
/// axis when its unit differs from the first series'.
pub fn drawn(p: &Plot) -> Vec<Drawn> {
    let first = p.series.first().map(|s| s.unit.as_str()).unwrap_or("");
    p.series
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let st = p.style.series_style(&s.name);
            let own = st.colour.as_deref().and_then(parse_colour);
            Drawn {
                axis: st.axis.unwrap_or(if s.unit != first { Axis::Second } else { Axis::First }),
                palette: i,
                colour: own,
                width: st.width.filter(|w| (0.5..=10.0).contains(w)).unwrap_or(LINE_WIDTH),
                // (the eleventh curve has the colour of the first: dashed, nobody takes it for that one)
                dashed: st.dashed || (own.is_none() && i / PALETTE.len() % 2 == 1),
                markers: st.markers,
                visible: st.visible,
            }
        })
        .collect()
}

/// Whether anything is drawn against the second axis.
pub fn has_second(p: &Plot) -> bool {
    drawn(p).iter().any(|d| d.axis == Axis::Second && d.visible)
}

/// The title: the style's, else the plot's own.
pub fn title(p: &Plot) -> String {
    if p.style.title.trim().is_empty() {
        p.title.clone()
    } else {
        p.style.title.clone()
    }
}

/// The style of an axis (`None`: the horizontal one).
pub fn axis_style(p: &Plot, axis: Option<Axis>) -> AxisStyle {
    match axis {
        None => p.style.x.clone(),
        Some(Axis::First) => p.style.y.clone(),
        Some(Axis::Second) => p.style.second(),
    }
}

/// An axis title: the style's, else the plot's own, else from the series on it: "Drag force
/// [N]" for one, "Force [N]" or "[m/s]" for several of one unit, their names for several
/// numbers without a unit.
pub fn axis_label(p: &Plot, axis: Option<Axis>) -> String {
    let own = axis_style(p, axis).label;
    if !own.trim().is_empty() {
        return own;
    }
    let Some(axis) = axis else { return p.x_label.clone() };
    if axis == Axis::First && !p.y_label.is_empty() {
        return p.y_label.clone();
    }
    let d = drawn(p);
    let on: Vec<&Series> = p.series.iter().zip(&d).filter(|(_, d)| d.axis == axis && d.visible).map(|(s, _)| s).collect();
    let on = if on.is_empty() { p.series.iter().zip(&d).filter(|(_, d)| d.axis == axis).map(|(s, _)| s).collect() } else { on };
    match on.as_slice() {
        [] => String::new(),
        [s] if s.unit.is_empty() => s.name.clone(),
        [s] => heading(&s.name, &s.unit),
        [s, rest @ ..] if rest.iter().all(|r| r.unit == s.unit) && !s.unit.is_empty() => {
            let quantity = match s.unit.as_str() {
                "N" => "Force ",
                "N m" | "N·m" => "Moment ",
                "Pa" => "Pressure ",
                "m/s" => "Velocity ",
                "m²" => "Area ",
                _ => "",
            };
            format!("{quantity}[{}]", s.unit)
        }
        several => {
            let names: Vec<&str> = several.iter().map(|s| s.name.as_str()).collect();
            let joined = names.join(", ");
            if joined.chars().count() <= 40 {
                joined
            } else {
                "Value".into()
            }
        }
    }
}

// ---------------------------------------------------------------- the data

/// The plot's data as a table: the horizontal axis first ("Physical time [s]"), then each
/// series headed with its unit ("Drag force [N]"); hidden series too. Series that share their
/// x values share one column of them; otherwise each series has its own x column. Missing
/// values are None.
pub fn data(p: &Plot) -> (Vec<String>, Vec<Vec<Option<f64>>>) {
    let val = |v: f64| v.is_finite().then_some(v);
    let shared = p.series.iter().all(|s| p.series.first().is_some_and(|f| f.x == s.x));
    if shared {
        let mut head = vec![p.x_label.clone()];
        head.extend(p.series.iter().map(|s| heading(&s.name, &s.unit)));
        let xs = p.series.first().map(|s| s.x.as_slice()).unwrap_or(&[]);
        let rows = xs.iter().enumerate().map(|(i, x)| std::iter::once(val(*x)).chain(p.series.iter().map(|s| s.y.get(i).copied().and_then(val))).collect()).collect();
        return (head, rows);
    }
    let mut head = vec![];
    for s in &p.series {
        head.push(format!("{} ({})", p.x_label, s.name));
        head.push(heading(&s.name, &s.unit));
    }
    let n = p.series.iter().map(|s| s.x.len()).max().unwrap_or(0);
    let rows = (0..n).map(|i| p.series.iter().flat_map(|s| [s.x.get(i).copied().and_then(val), s.y.get(i).copied().and_then(val)]).collect()).collect();
    (head, rows)
}

/// [`data`] as text, a line per row, the fields joined by `sep`: a tab for the clipboard
/// (pastes into a spreadsheet), a comma for a CSV file (headings with a comma or a quote
/// quoted). Numbers in full precision; a missing value is an empty field.
pub fn data_text(p: &Plot, sep: char) -> String {
    let (head, rows) = data(p);
    let field = |s: &str| if sep == ',' && (s.contains(',') || s.contains('"')) { format!("\"{}\"", s.replace('"', "\"\"")) } else { s.to_string() };
    let mut out = head.iter().map(|h| field(h)).collect::<Vec<_>>().join(&sep.to_string());
    out.push('\n');
    for r in rows {
        out += &r.iter().map(|v| v.map(|v| format!("{v}")).unwrap_or_default()).collect::<Vec<_>>().join(&sep.to_string());
        out.push('\n');
    }
    out
}

// ---------------------------------------------------------------- the layout

/// How a value maps to a pixel along one axis.
#[derive(Clone, Copy, Debug)]
struct Scale {
    lo: f64,
    hi: f64,
    log: bool,
    reverse: bool,
    /// The pixels of `lo` and `hi` (before reversing).
    p0: f64,
    p1: f64,
}

impl Scale {
    fn t(&self, v: f64) -> f64 {
        if self.log {
            v.log10()
        } else {
            v
        }
    }

    fn px(&self, v: f64) -> Option<f64> {
        if self.log && v <= 0.0 {
            return None;
        }
        let (a, b) = (self.t(self.lo), self.t(self.hi));
        let f = (self.t(v) - a) / (b - a);
        let f = if self.reverse { 1.0 - f } else { f };
        Some(self.p0 + f * (self.p1 - self.p0))
    }
}

/// Where a text sits on its point.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Anchor {
    Start,
    Middle,
    End,
}

/// What a mark is painted with.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Paint {
    Grid,
    Frame,
    Muted,
    Fg,
    Series(usize, Option<[u8; 3]>),
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum TextKind {
    Tick,
    Axis,
    Title,
    Legend,
}

/// One thing drawn, in pixels from the top left.
#[derive(Clone, Debug)]
enum Mark {
    Grid([f64; 2], [f64; 2]),
    /// The plot area.
    Frame([f64; 4]),
    /// A series: points, its index and own colour, width, dashes, markers.
    Line { pts: Vec<[f64; 2]>, paint: Paint, width: f64, dashed: bool, markers: bool },
    Text { at: [f64; 2], s: String, anchor: Anchor, vertical: bool, kind: TextKind },
    /// A legend sample of a series' line.
    Swatch { at: [f64; 2], len: f64, paint: Paint, width: f64, dashed: bool },
}

/// The text size a layout counts with: the advance of one character and the height of capitals,
/// pixels.
#[derive(Clone, Copy, Debug)]
struct Metrics {
    cw: f64,
    th: f64,
}

/// A plot laid out at a size: its marks, the plot area, and whether there was data at all.
struct Figure {
    w: f64,
    h: f64,
    /// The plot area: x, y, width, height.
    area: [f64; 4],
    marks: Vec<Mark>,
    /// The visible series with a legend entry (name, paint, width, dashes).
    legend: Vec<(String, Paint, f64, bool)>,
    empty: bool,
}

/// The parts drawn inside the picture (a standalone picture has its title and legend; the
/// HTML report shows them around it).
#[derive(Clone, Copy)]
struct Parts {
    title: bool,
    legend: bool,
}

/// The ranges a plot is drawn over: the horizontal axis's, and each vertical axis's that has a
/// visible series on it. A range comes from the data in view (the last `window` of the run, or
/// all of it; a vertical axis leaves out the first tenth of a run's history, so the start-up does
/// not flatten the rest) unless the axis is locked.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ranges {
    pub x: (f64, f64),
    pub first: Option<(f64, f64)>,
    pub second: Option<(f64, f64)>,
    /// Nothing to draw.
    pub empty: bool,
}

/// The locked ends of axis `a` that can be drawn: finite, above zero on a log axis, and the
/// minimum below the maximum. What cannot be drawn is left out, so the axis follows its data
/// there ([`fluidcraft_case::plotstyle::PlotStyle::problems`] warns about it).
fn locks(a: &AxisStyle) -> (Option<f64>, Option<f64>) {
    let ok = |v: &f64| v.is_finite() && (!a.log || *v > 0.0);
    match (a.min.filter(ok), a.max.filter(ok)) {
        (Some(lo), Some(hi)) if lo >= hi => (None, None),
        ends => ends,
    }
}

/// The ranges `p` is drawn over.
pub fn ranges(p: &Plot) -> Ranges {
    let d = drawn(p);
    let sx = &p.style.x;
    let shown: Vec<usize> = (0..p.series.len()).filter(|&i| d[i].visible).collect();
    let pts: Vec<Vec<(f64, f64)>> = p.series.iter().map(points).collect();
    // the horizontal range: the data's, the last `window` of it, or what is locked
    let xr = range(shown.iter().flat_map(|&i| pts[i].iter().map(|q| q.0)).filter(|x| !sx.log || *x > 0.0));
    let (mut x0, mut x1) = xr.unwrap_or((0.0, 1.0));
    let full = p.history && sx.window.is_none() && !sx.locked();
    if let Some(win) = sx.window.filter(|w| *w > 0.0 && w.is_finite()) {
        x0 = x0.max(x1 - win);
    }
    let (lo, hi) = locks(sx);
    x0 = lo.unwrap_or(x0);
    x1 = hi.unwrap_or(x1);
    if x1 <= x0 {
        (x0, x1) = if sx.log { (x0 / 2.0, x0 * 2.0) } else { (x0 - 0.5, x0 + 0.5) };
    }
    // a vertical range for each axis, from the points in the horizontal range; the y range of
    // the whole run leaves out its start-up transient (the first `SKIP` of it), which would
    // otherwise flatten the part of the run that matters: the curve is clipped instead. A plot
    // of anything but the run has no start-up: the peak of the suction at the nose of a wing
    // section and the first value of a study are in the first tenth too
    let yrange = |axis: Axis, a: &AxisStyle| -> Option<(f64, f64)> {
        let on: Vec<usize> = shown.iter().copied().filter(|&i| d[i].axis == axis).collect();
        if on.is_empty() {
            return None;
        }
        let inside = |q: &&(f64, f64)| q.0 >= x0 && q.0 <= x1 && (!a.log || q.1 > 0.0);
        let settled = |q: &&(f64, f64)| !full || q.0 >= x0 + SKIP * (x1 - x0);
        let r = range(on.iter().flat_map(|&i| pts[i].iter().filter(inside).filter(settled).map(|q| q.1))).or_else(|| range(on.iter().flat_map(|&i| pts[i].iter().filter(inside).map(|q| q.1))));
        let (mut lo, mut hi) = match r {
            Some((lo, hi)) if a.log => {
                let (l, u) = (lo.log10(), hi.log10());
                let pad = if u > l { 0.05 * (u - l) } else { 0.5 };
                (10f64.powf(l - pad), 10f64.powf(u + pad))
            }
            Some((lo, hi)) => {
                let pad = if hi > lo { 0.05 * (hi - lo) } else { 0.5 * lo.abs().max(1.0) };
                (lo - pad, hi + pad)
            }
            None if a.log => (0.1, 10.0),
            None => (0.0, 1.0),
        };
        let (min, max) = locks(a);
        lo = min.unwrap_or(lo);
        hi = max.unwrap_or(hi);
        if hi <= lo {
            (lo, hi) = if a.log { (lo / 2.0, lo * 2.0) } else { (lo - 0.5, lo + 0.5) };
        }
        Some((lo, hi))
    };
    let first = yrange(Axis::First, &p.style.y);
    let second = yrange(Axis::Second, &p.style.second());
    let has_points = shown.iter().any(|&i| !pts[i].is_empty());
    Ranges { x: (x0, x1), first, second, empty: xr.is_none() || !has_points || (first.is_none() && second.is_none()) }
}

fn layout(p: &Plot, w: f64, h: f64, m: Metrics, parts: Parts) -> Figure {
    let d = drawn(p);
    let sx = p.style.x.clone();
    let (sy1, sy2) = (p.style.y.clone(), p.style.second());
    let shown: Vec<usize> = (0..p.series.len()).filter(|&i| d[i].visible).collect();
    let pts: Vec<Vec<(f64, f64)>> = p.series.iter().map(points).collect();
    let rg = ranges(p);
    let empty = rg.empty;
    let (mut x0, mut x1) = rg.x;
    // some room beside the first and the last point of a plot that is not of a run: on the frame
    // itself their marks are cut in two, and a curve that rises straight from its first point (the
    // pressure at a nose) cannot be told from the frame
    if !p.history && !sx.log && !sx.locked() && sx.window.is_none() {
        let room = 0.02 * (x1 - x0);
        (x0, x1) = (x0 - room, x1 + room);
    }
    let (r1, second) = match (rg.first, rg.second) {
        (Some(a), b) => (a, b),
        // everything shown is on the second axis: it is the only one, on the first's side
        (None, Some(b)) => (b, None),
        (None, None) => (if sy1.log { (0.1, 10.0) } else { (0.0, 1.0) }, None),
    };
    let only_second = rg.first.is_none() && rg.second.is_some();
    let (style1, style2) = if only_second { (sy2.clone(), sy1.clone()) } else { (sy1.clone(), sy2.clone()) };
    let tick_list = |lo: f64, hi: f64, a: &AxisStyle, n: usize| if a.log { log_ticks(lo, hi) } else { ticks(lo, hi, n) };
    let t1 = labelled(tick_list(r1.0, r1.1, &style1, 5), &style1);
    let t2 = second.map(|(lo, hi)| labelled(tick_list(lo, hi, &style2, 5), &style2)).unwrap_or_default();
    let labelx = axis_label(p, None);
    let tx = labelled(if sx.log { log_ticks(x0, x1) } else { ticks_along(&labelx, x0, x1, 7) }, &sx);
    let label1 = axis_label(p, Some(if only_second { Axis::Second } else { Axis::First }));
    let label2 = if second.is_some() { axis_label(p, Some(Axis::Second)) } else { String::new() };
    let wide = |t: &[(f64, String)]| t.iter().map(|(_, s)| s.chars().count()).max().unwrap_or(1) as f64 * m.cw;
    // the legend: rows of a sample line and the series' name
    let legend: Vec<(String, Paint, f64, bool)> = if shown.len() > 1 {
        shown.iter().map(|&i| (p.series[i].name.clone(), Paint::Series(d[i].palette, d[i].colour), d[i].width, d[i].dashed)).collect()
    } else {
        vec![]
    };
    let gap = (m.th * 0.6).max(4.0);
    let pad = gap;
    let item = |s: &str| 2.5 * m.th + gap * 0.5 + s.chars().count() as f64 * m.cw + 2.0 * gap;
    let mut legend_rows = 0;
    if parts.legend && !legend.is_empty() {
        let mut x = pad;
        legend_rows = 1;
        for (s, ..) in &legend {
            if x + item(s) > w - pad && x > pad {
                legend_rows += 1;
                x = pad;
            }
            x += item(s);
        }
    }
    let top = pad + if parts.title { 2.0 * m.th + gap } else { 0.0 } + m.th * 0.5;
    let left = pad + m.th + gap + wide(&t1) + gap;
    let right = if second.is_some() { gap + wide(&t2) + gap + m.th + pad } else { pad + m.cw * 2.0 };
    let bottom = gap + m.th + gap + m.th + pad + legend_rows as f64 * (m.th + gap) * 1.4;
    let area = [left, top, (w - left - right).max(10.0), (h - top - bottom).max(10.0)];
    let [ax, ay, aw, ah] = area;
    let scale_x = Scale { lo: x0, hi: x1, log: sx.log, reverse: sx.reverse, p0: ax, p1: ax + aw };
    let scale_y = |r: (f64, f64), a: &AxisStyle| Scale { lo: r.0, hi: r.1, log: a.log, reverse: a.reverse, p0: ay + ah, p1: ay };
    let s1 = scale_y(r1, &style1);
    let s2 = second.map(|r| scale_y(r, &style2));
    let mut marks = vec![];
    if parts.title {
        marks.push(Mark::Text { at: [w / 2.0, pad + m.th], s: title(p), anchor: Anchor::Middle, vertical: false, kind: TextKind::Title });
    }
    for (t, s) in &t1 {
        if let Some(y) = s1.px(*t) {
            marks.push(Mark::Grid([ax, y], [ax + aw, y]));
            marks.push(Mark::Text { at: [ax - gap, y + m.th / 2.0], s: s.clone(), anchor: Anchor::End, vertical: false, kind: TextKind::Tick });
        }
    }
    if let Some(s2) = &s2 {
        for (t, s) in &t2 {
            if let Some(y) = s2.px(*t) {
                marks.push(Mark::Text { at: [ax + aw + gap, y + m.th / 2.0], s: s.clone(), anchor: Anchor::Start, vertical: false, kind: TextKind::Tick });
            }
        }
    }
    for (t, s) in &tx {
        if let Some(x) = scale_x.px(*t) {
            marks.push(Mark::Grid([x, ay], [x, ay + ah]));
            marks.push(Mark::Text { at: [x, ay + ah + gap + m.th], s: s.clone(), anchor: Anchor::Middle, vertical: false, kind: TextKind::Tick });
        }
    }
    marks.push(Mark::Frame(area));
    let cols = aw.max(1.0) as usize;
    for &i in &shown {
        let on_second = d[i].axis == Axis::Second && !only_second;
        let sy = match (&s2, on_second) {
            (Some(s2), true) => s2,
            _ => &s1,
        };
        let inside: Vec<(f64, f64)> = pts[i].iter().copied().filter(|q| (!sx.log || q.0 > 0.0) && (!(if on_second { &style2 } else { &style1 }).log || q.1 > 0.0)).collect();
        // the points just outside the horizontal range keep the line going to the frame
        let lo = inside.partition_point(|q| q.0 < x0).saturating_sub(1);
        let hi = (inside.partition_point(|q| q.0 <= x1) + 1).min(inside.len());
        let part = if lo < hi && inside.windows(2).all(|w| w[0].0 <= w[1].0) { &inside[lo..hi] } else { &inside[..] };
        let line: Vec<[f64; 2]> = thin_points(part, cols).iter().filter_map(|&(x, y)| Some([scale_x.px(x)?, sy.px(y)?])).collect();
        // few points (a study): mark each one
        let markers = d[i].markers || line.len() <= 40;
        marks.push(Mark::Line { pts: line, paint: Paint::Series(d[i].palette, d[i].colour), width: d[i].width, dashed: d[i].dashed, markers });
    }
    marks.push(Mark::Text { at: [ax + aw / 2.0, ay + ah + 2.0 * gap + 2.0 * m.th], s: labelx, anchor: Anchor::Middle, vertical: false, kind: TextKind::Axis });
    marks.push(Mark::Text { at: [pad + m.th, ay + ah / 2.0], s: label1, anchor: Anchor::Middle, vertical: true, kind: TextKind::Axis });
    if second.is_some() {
        marks.push(Mark::Text { at: [w - pad, ay + ah / 2.0], s: label2, anchor: Anchor::Middle, vertical: true, kind: TextKind::Axis });
    }
    if parts.legend {
        let mut x = pad;
        let mut y = ay + ah + 3.0 * gap + 2.0 * m.th + m.th * 1.4;
        for (s, paint, width, dashed) in &legend {
            if x + item(s) > w - pad && x > pad {
                x = pad;
                y += (m.th + gap) * 1.4;
            }
            marks.push(Mark::Swatch { at: [x, y - m.th / 2.0], len: 2.5 * m.th, paint: *paint, width: *width, dashed: *dashed });
            marks.push(Mark::Text { at: [x + 2.5 * m.th + gap * 0.5, y], s: s.clone(), anchor: Anchor::Start, vertical: false, kind: TextKind::Legend });
            x += item(s);
        }
    }
    Figure { w, h, area, marks, legend, empty }
}

// ---------------------------------------------------------------- SVG

fn dash(width: f64) -> String {
    format!("{:.1} {:.1}", 4.0 * width.max(1.0), 3.0 * width.max(1.0))
}

fn path_d(pts: &[[f64; 2]]) -> String {
    pts.iter().map(|q| format!("{:.1},{:.1}", q[0], q[1])).collect::<Vec<_>>().join(" ")
}

/// The plot as an `<svg>` element for the HTML report, its legend under it.
pub fn svg(p: &Plot) -> String {
    let f = layout(p, W, H, Metrics { cw: 7.0, th: 12.0 }, Parts { title: false, legend: false });
    if f.empty {
        return format!("<p class=\"muted\">{}: no data</p>", esc(&title(p)));
    }
    let [ax, ay, aw, ah] = f.area;
    let mut o = format!("<svg class=\"plot\" viewBox=\"0 0 {W} {H}\" role=\"img\" aria-label=\"{}\">", esc(&title(p)));
    let clip = CLIP_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    o += &format!("<clipPath id=\"pc{clip}\"><rect x=\"{ax:.1}\" y=\"{ay:.1}\" width=\"{aw:.1}\" height=\"{ah:.1}\"/></clipPath>");
    let class = |paint: &Paint| match paint {
        Paint::Series(i, None) => (format!("c{}", i % PALETTE.len()), String::new()),
        Paint::Series(i, Some(c)) => (format!("c{}", i % PALETTE.len()), format!(" style=\"stroke:{}\"", fluidcraft_case::plotstyle::colour_hex(*c))),
        _ => (String::new(), String::new()),
    };
    for mk in &f.marks {
        match mk {
            Mark::Grid(a, b) => o += &format!("<line class=\"grid\" x1=\"{:.1}\" x2=\"{:.1}\" y1=\"{:.1}\" y2=\"{:.1}\"/>", a[0], b[0], a[1], b[1]),
            Mark::Frame([x, y, w, h]) => o += &format!("<rect class=\"frame\" x=\"{x:.1}\" y=\"{y:.1}\" width=\"{w:.1}\" height=\"{h:.1}\"/>"),
            Mark::Line { pts, paint, width, dashed, markers } => {
                let (c, st) = class(paint);
                let extra = format!("{}{}", if (*width - LINE_WIDTH).abs() > 1e-9 { format!(" stroke-width=\"{width}\"") } else { String::new() }, if *dashed { format!(" stroke-dasharray=\"{}\"", dash(*width)) } else { String::new() });
                o += &format!("<g clip-path=\"url(#pc{clip})\"><polyline class=\"line {c}\"{st}{extra} points=\"{}\"/>", path_d(pts));
                if *markers {
                    for q in pts {
                        o += &format!("<circle class=\"pt {c}\"{st} cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.5\"/>", q[0], q[1]);
                    }
                }
                o += "</g>";
            }
            Mark::Text { at, s, anchor, vertical, kind } => {
                let a = match anchor {
                    Anchor::Start => "start",
                    Anchor::Middle => "middle",
                    Anchor::End => "end",
                };
                let cls = if *kind == TextKind::Tick { "tick" } else { "axis" };
                if *vertical {
                    o += &format!("<text class=\"{cls}\" transform=\"translate({:.1} {:.1}) rotate(-90)\" text-anchor=\"{a}\">{}</text>", at[0], at[1], esc(s));
                } else {
                    o += &format!("<text class=\"{cls}\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"{a}\">{}</text>", at[0], at[1], esc(s));
                }
            }
            Mark::Swatch { .. } => {}
        }
    }
    o += "</svg>";
    if f.legend.len() > 1 {
        o += "<div class=\"legend\">";
        for (s, paint, _, dashed) in &f.legend {
            let (mut c, _) = class(paint);
            if *dashed {
                c += " da";
            }
            let own = match paint {
                Paint::Series(_, Some(rgb)) => format!(" style=\"background:{}\"", fluidcraft_case::plotstyle::colour_hex(*rgb)),
                _ => String::new(),
            };
            o += &format!("<span><i class=\"sw {c}\"{own}></i>{}</span>", esc(s));
        }
        o += "</div>";
    }
    o
}

/// The picture sizes a plot is drawn at, pixels.
pub const SIZES: std::ops::RangeInclusive<u32> = 64..=4096;

/// How large text is drawn in a picture `w` × `h` pixels: a multiple of the bitmap font.
fn text_scale(w: u32, h: u32) -> u32 {
    ((w as f64 / 560.0).min(h as f64 / 280.0).floor() as u32).clamp(1, 4)
}

fn rgb(paint: Paint) -> [u8; 3] {
    match paint {
        Paint::Grid => GRID,
        Paint::Frame | Paint::Muted => MUTED,
        Paint::Fg => FG,
        Paint::Series(i, own) => own.unwrap_or(PALETTE[i % PALETTE.len()]),
    }
}

fn hex(paint: Paint) -> String {
    fluidcraft_case::plotstyle::colour_hex(rgb(paint))
}

/// The plot as a standalone SVG file `w` × `h` pixels: its title and legend inside, colours of
/// the light theme written out, so it shows the same anywhere.
pub fn svg_document(p: &Plot, w: u32, h: u32) -> String {
    let k = text_scale(w, h) as f64;
    let f = layout(p, w as f64, h as f64, Metrics { cw: 6.0 * k, th: 7.0 * k }, Parts { title: true, legend: true });
    let [ax, ay, aw, ah] = f.area;
    let mut o = format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" font-family=\"DejaVu Sans Mono, Menlo, Consolas, monospace\" font-size=\"{:.0}\">\n<title>{}</title>\n<rect width=\"{w}\" height=\"{h}\" fill=\"{}\"/>\n<clipPath id=\"area\"><rect x=\"{ax:.1}\" y=\"{ay:.1}\" width=\"{aw:.1}\" height=\"{ah:.1}\"/></clipPath>\n",
        10.0 * k,
        esc(&title(p)),
        fluidcraft_case::plotstyle::colour_hex(BG)
    );
    for mk in &f.marks {
        match mk {
            Mark::Grid(a, b) => o += &format!("<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"{k}\"/>\n", a[0], a[1], b[0], b[1], hex(Paint::Grid)),
            Mark::Frame([x, y, w, h]) => o += &format!("<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{w:.1}\" height=\"{h:.1}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{k}\"/>\n", hex(Paint::Frame)),
            Mark::Line { pts, paint, width, dashed, markers } => {
                let wd = width * k;
                let dash = if *dashed { format!(" stroke-dasharray=\"{}\"", dash(wd)) } else { String::new() };
                o += &format!(
                    "<g clip-path=\"url(#area)\"><polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{wd:.2}\" stroke-linejoin=\"round\"{dash}/>",
                    path_d(pts),
                    hex(*paint)
                );
                if *markers {
                    for q in pts {
                        o += &format!("<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{:.1}\" fill=\"{}\"/>", q[0], q[1], 2.5 * k, hex(*paint));
                    }
                }
                o += "</g>\n";
            }
            Mark::Text { at, s, anchor, vertical, kind } => {
                let a = match anchor {
                    Anchor::Start => "start",
                    Anchor::Middle => "middle",
                    Anchor::End => "end",
                };
                let (fill, weight) = match kind {
                    TextKind::Title => (hex(Paint::Fg), " font-weight=\"bold\""),
                    TextKind::Legend => (hex(Paint::Fg), ""),
                    _ => (hex(Paint::Muted), ""),
                };
                let pos = if *vertical { format!("transform=\"translate({:.1} {:.1}) rotate(-90)\"", at[0], at[1]) } else { format!("x=\"{:.1}\" y=\"{:.1}\"", at[0], at[1]) };
                o += &format!("<text {pos} text-anchor=\"{a}\" fill=\"{fill}\"{weight}>{}</text>\n", esc(s));
            }
            Mark::Swatch { at, len, paint, width, dashed } => {
                let wd = width * k;
                let dash = if *dashed { format!(" stroke-dasharray=\"{}\"", dash(wd)) } else { String::new() };
                o += &format!("<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"{wd:.2}\"{dash}/>\n", at[0], at[1], at[0] + len, at[1], hex(*paint));
            }
        }
    }
    if f.empty {
        o += &format!("<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"{}\">no data</text>\n", ax + aw / 2.0, ay + ah / 2.0, hex(Paint::Muted));
    }
    o += "</svg>\n";
    o
}

// ---------------------------------------------------------------- PNG

/// Paint colour `c` over pixel (x, y) at opacity `a` (0 to 1), when it is inside `clip`.
fn blend(img: &mut Image, x: i64, y: i64, c: [u8; 3], a: f64, clip: [f64; 4]) {
    let (fx, fy) = (x as f64 + 0.5, y as f64 + 0.5);
    if x < 0 || y < 0 || x >= img.width as i64 || y >= img.height as i64 || fx < clip[0] || fy < clip[1] || fx > clip[0] + clip[2] || fy > clip[1] + clip[3] || a <= 0.0 {
        return;
    }
    let i = (y as usize * img.width as usize + x as usize) * 4;
    let a = a.min(1.0);
    for (dst, src) in img.rgba[i..i + 3].iter_mut().zip(c) {
        *dst = (*dst as f64 * (1.0 - a) + src as f64 * a).round() as u8;
    }
    img.rgba[i + 3] = 255;
}

/// An antialiased line from `a` to `b`, `width` pixels wide.
fn segment(img: &mut Image, a: [f64; 2], b: [f64; 2], width: f64, c: [u8; 3], clip: [f64; 4]) {
    let hw = width / 2.0;
    let (x0, x1) = ((a[0].min(b[0]) - hw - 1.0).floor() as i64, (a[0].max(b[0]) + hw + 1.0).ceil() as i64);
    let (y0, y1) = ((a[1].min(b[1]) - hw - 1.0).floor() as i64, (a[1].max(b[1]) + hw + 1.0).ceil() as i64);
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let len2 = dx * dx + dy * dy;
    for y in y0.max(0)..=y1.min(img.height as i64 - 1) {
        for x in x0.max(0)..=x1.min(img.width as i64 - 1) {
            let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
            let t = if len2 > 0.0 { (((px - a[0]) * dx + (py - a[1]) * dy) / len2).clamp(0.0, 1.0) } else { 0.0 };
            let (qx, qy) = (a[0] + t * dx - px, a[1] + t * dy - py);
            let dist = (qx * qx + qy * qy).sqrt();
            let cover = (hw + 0.5 - dist).clamp(0.0, 1.0);
            if cover > 0.0 {
                // a pixel already painted by the previous segment of the line keeps its colour
                let i = (y as usize * img.width as usize + x as usize) * 4;
                if img.rgba[i..i + 3] != c {
                    blend(img, x, y, c, cover, clip);
                }
            }
        }
    }
}

/// A line through `pts`, `width` pixels wide, dashed or not.
fn polyline(img: &mut Image, pts: &[[f64; 2]], width: f64, dashed: bool, c: [u8; 3], clip: [f64; 4]) {
    let (on, off) = (4.0 * width.max(1.0), 3.0 * width.max(1.0));
    let mut along = 0.0;
    for s in pts.windows(2) {
        let (a, b) = (s[0], s[1]);
        let len = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
        if !dashed {
            segment(img, a, b, width, c, clip);
            continue;
        }
        // the pieces of this segment that fall on a dash
        let mut t = 0.0;
        while t < len {
            let phase = (along + t) % (on + off);
            let (draw, rest) = if phase < on { (true, on - phase) } else { (false, on + off - phase) };
            let t1 = (t + rest).min(len);
            if draw && len > 0.0 {
                let p = |u: f64| [a[0] + (b[0] - a[0]) * u / len, a[1] + (b[1] - a[1]) * u / len];
                segment(img, p(t), p(t1), width, c, clip);
            }
            t = t1;
        }
        along += len;
    }
}

fn disc(img: &mut Image, at: [f64; 2], r: f64, c: [u8; 3], clip: [f64; 4]) {
    for y in (at[1] - r - 1.0).floor() as i64..=(at[1] + r + 1.0).ceil() as i64 {
        for x in (at[0] - r - 1.0).floor() as i64..=(at[0] + r + 1.0).ceil() as i64 {
            let d = ((x as f64 + 0.5 - at[0]).powi(2) + (y as f64 + 0.5 - at[1]).powi(2)).sqrt();
            blend(img, x, y, c, (r + 0.5 - d).clamp(0.0, 1.0), clip);
        }
    }
}

/// Text in the bitmap font, `k` times its size, its baseline at `at` and placed along it as
/// `anchor` says; vertical text is turned a quarter to the left and reads upwards, as SVG's
/// rotate(-90) turns it.
fn text(img: &mut Image, at: [f64; 2], s: &str, k: u32, anchor: Anchor, vertical: bool, c: [u8; 3]) {
    use fluidcraft_post::font;
    let wpx = font::width(s, k) as f64;
    let shift = match anchor {
        Anchor::Start => 0.0,
        Anchor::Middle => wpx / 2.0,
        Anchor::End => wpx,
    };
    let all = [0.0, 0.0, img.width as f64, img.height as f64];
    let ascent = (font::ASCENT * k) as f64;
    for (cx, cy) in font::dots(s) {
        for dy in 0..k {
            for dx in 0..k {
                // along the text and down from the top of capitals, pixels
                let (u, v) = ((cx * k + dx) as f64 - shift, (cy * k + dy) as f64 - ascent);
                let (x, y) = if vertical { (at[0] + v, at[1] - u) } else { (at[0] + u, at[1] + v) };
                blend(img, x.floor() as i64, y.floor() as i64, c, 1.0, all);
            }
        }
    }
}

/// The plot as a PNG picture `w` × `h` pixels (each 64 to 4096): its title and legend inside,
/// on the light theme's colours.
pub fn png(p: &Plot, w: u32, h: u32) -> Vec<u8> {
    let (w, h) = (w.clamp(*SIZES.start(), *SIZES.end()), h.clamp(*SIZES.start(), *SIZES.end()));
    let k = text_scale(w, h);
    let f = layout(p, w as f64, h as f64, Metrics { cw: 6.0 * k as f64, th: 7.0 * k as f64 }, Parts { title: true, legend: true });
    let mut img = Image::new(w, h, [BG[0], BG[1], BG[2], 255]);
    let all = [0.0, 0.0, f.w, f.h];
    let kf = k as f64;
    for mk in &f.marks {
        match mk {
            Mark::Grid(a, b) => segment(&mut img, *a, *b, kf, GRID, all),
            Mark::Frame([x, y, w, h]) => {
                let c = [[*x, *y], [x + w, *y], [x + w, y + h], [*x, y + h], [*x, *y]];
                polyline(&mut img, &c, kf, false, MUTED, all);
            }
            Mark::Line { pts, paint, width, dashed, markers } => {
                let c = rgb(*paint);
                let clip = f.area;
                if pts.len() == 1 {
                    disc(&mut img, pts[0], 2.5 * kf, c, clip);
                }
                polyline(&mut img, pts, width * kf, *dashed, c, clip);
                if *markers {
                    for q in pts {
                        disc(&mut img, *q, 2.5 * kf, c, clip);
                    }
                }
            }
            Mark::Text { at, s, anchor, vertical, kind } => {
                let c = if matches!(kind, TextKind::Title | TextKind::Legend) { FG } else { MUTED };
                text(&mut img, *at, s, k, *anchor, *vertical, c);
                // the title in bold: once more, a pixel to the right
                if *kind == TextKind::Title {
                    text(&mut img, [at[0] + 1.0, at[1]], s, k, *anchor, *vertical, c);
                }
            }
            Mark::Swatch { at, len, paint, width, dashed } => polyline(&mut img, &[*at, [at[0] + len, at[1]]], width * kf, *dashed, rgb(*paint), all),
        }
    }
    if f.empty {
        let [ax, ay, aw, ah] = f.area;
        text(&mut img, [ax + aw / 2.0, ay + ah / 2.0], "no data", k, Anchor::Middle, false, MUTED);
    }
    img.to_png()
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::plotstyle::{PlotStyle, SeriesStyle};

    fn series(name: &str, unit: &str, y: impl Fn(f64) -> f64) -> Series {
        let x: Vec<f64> = (0..200).map(|i| i as f64 * 0.01).collect();
        Series { name: name.into(), unit: unit.into(), y: x.iter().map(|&x| y(x)).collect(), x }
    }

    fn plot(series: Vec<Series>) -> Plot {
        Plot { title: "Forces".into(), x_label: "Physical time [s]".into(), y_label: String::new(), series, history: true, style: PlotStyle::default() }
    }

    #[test]
    fn nice_ticks() {
        let t = ticks(0.0, 1.0, 5);
        assert_eq!(t.len(), 6);
        assert!(t.iter().zip([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]).all(|(a, b)| (a - b).abs() < 1e-12), "{t:?}");
        let t = ticks(-3.7, 12.2, 5);
        assert!(t.first().unwrap() >= &-3.7 && t.last().unwrap() <= &12.2 && t.len() >= 3);
        assert_eq!(log_ticks(1e-4, 2.0), [1e-4, 1e-3, 1e-2, 1e-1, 1.0]);
        assert_eq!(log_ticks(3.0, 60.0), [5.0, 10.0, 20.0, 50.0]);
        let log = AxisStyle { log: true, ..Default::default() };
        let written = |at: &[f64], a: &AxisStyle| labelled(at.to_vec(), a).into_iter().map(|t| t.1).collect::<Vec<_>>();
        assert_eq!(written(&[2e-5, 1e-4, 0.01, 0.05, 1000.0, 20_000.0, 1e5], &log), ["2e-5", "1e-4", "0.01", "0.05", "1000", "20000", "1e5"]);
    }

    /// The wind of eight directions has its marks at them, and an angle of a few degrees the same as other axes.
    #[test]
    fn an_axis_in_degrees_goes_by_parts_of_a_turn() {
        let eighths: Vec<f64> = (0..8).map(|i| 45.0 * f64::from(i)).collect();
        assert_eq!(ticks_along("Wind from [°]", -6.3, 321.3, 7), eighths);
        assert_eq!(ticks_along("Wind from [°]", 0.0, 360.0, 4), [0.0, 90.0, 180.0, 270.0, 360.0]);
        assert_eq!(ticks_along("Angle of attack [°]", -30.0, 30.0, 5), [-30.0, -15.0, 0.0, 15.0, 30.0]);
        for (label, lo, hi) in [("Angle of attack [°]", -5.0, 15.0), ("Speed [m/s]", 0.0, 315.0), ("Temperature [°C]", 0.0, 315.0)] {
            assert_eq!(ticks_along(label, lo, hi, 7), ticks(lo, hi, 7), "{label}");
        }
    }

    /// The numbers along an axis say where they stand, and are all written the same way.
    #[test]
    fn a_tick_has_the_digits_that_tell_it_from_the_next() {
        let written = |lo: f64, hi: f64, n: usize| labelled(ticks(lo, hi, n), &AxisStyle::default()).into_iter().map(|t| t.1).collect::<Vec<_>>();
        // (four decimals said 0.0113 and 0.0108 here)
        assert_eq!(written(0.01, 0.01125, 5), ["0.01", "0.01025", "0.0105", "0.01075", "0.011", "0.01125"]);
        // a pressure close to that of the air: each of them was 1.01e5
        assert_eq!(written(101_315.0, 101_335.0, 4), ["101315", "101320", "101325", "101330", "101335"]);
        assert_eq!(written(0.0, 2e5, 4), ["0", "50000", "100000", "150000", "200000"]);
        assert_eq!(written(0.0, 2e6, 4), ["0", "5e5", "1e6", "1.5e6", "2e6"]);
        assert_eq!(written(-1e-4, 1.5e-4, 5), ["-1e-4", "-5e-5", "0", "5e-5", "1e-4", "1.5e-4"]);
        assert_eq!(written(0.0, 0.002, 4), ["0", "0.0005", "0.001", "0.0015", "0.002"]);
        // an axis of one value, and one with a format of its own
        assert_eq!(written(3.25, 3.25, 5), ["3.25"]);
        let two = AxisStyle { format: NumberFormat::Fixed(2), ..Default::default() };
        assert_eq!(tick_label(0.01125, 0.00025, 0.012, &two), "0.01");
    }

    #[test]
    fn thinning_keeps_peak() {
        let n = 100_000;
        let mut y = vec![0.0; n];
        y[54_321] = 9.0;
        let s = Series { name: "p".into(), x: (0..n).map(|i| i as f64).collect(), y, unit: String::new() };
        let t = thin(&s, 500);
        assert!(t.len() <= 1002);
        assert!(t.iter().any(|p| p.1 == 9.0));
        assert_eq!(t.last().unwrap().0, (n - 1) as f64);
    }

    #[test]
    fn svg_handles_flat_and_empty() {
        let flat = Plot { y_label: "y".into(), ..plot(vec![Series { name: "s".into(), x: vec![0.0, 1.0], y: vec![2.0, 2.0], unit: String::new() }]) };
        assert!(svg(&flat).starts_with("<svg"));
        let empty = Plot { series: vec![], ..flat };
        assert!(svg(&empty).contains("no data"));
        assert!(png(&empty, 300, 200).starts_with(b"\x89PNG"));
    }

    #[test]
    fn a_series_in_another_unit_goes_on_the_second_axis() {
        let p = plot(vec![series("Drag force", "N", |t| 10.0 + t), series("Lift force", "N", |t| 2.0 * t), series("Drag coefficient", "", |t| 0.4 + 0.01 * t)]);
        let d = drawn(&p);
        assert_eq!(d.iter().map(|d| d.axis).collect::<Vec<_>>(), [Axis::First, Axis::First, Axis::Second]);
        assert_eq!(axis_label(&p, Some(Axis::First)), "Force [N]");
        assert_eq!(axis_label(&p, Some(Axis::Second)), "Drag coefficient");
        assert_eq!(axis_label(&p, None), "Physical time [s]");
        let s = svg(&p);
        assert!(s.contains("Force [N]") && s.contains("Drag coefficient"), "both axes are titled: {s}");
        // the style puts it back, and titles the first axis
        let mut p2 = p.clone();
        p2.style.series.insert("Drag coefficient".into(), SeriesStyle { axis: Some(Axis::First), ..Default::default() });
        p2.style.y.label = "Everything".into();
        assert!(!has_second(&p2));
        assert_eq!(axis_label(&p2, Some(Axis::First)), "Everything");
    }

    #[test]
    fn pictures_follow_the_style() {
        let mut p = plot(vec![series("Drag force", "N", |t| 1.0 + t * t), series("Residual", "", |t| 10f64.powf(-t))]);
        p.style.title = "Run 3".into();
        p.style.series.insert("Drag force".into(), SeriesStyle { colour: Some("#ff0000".into()), width: Some(4.0), dashed: true, ..Default::default() });
        p.style.y2 = Some(AxisStyle { log: true, ..Default::default() });
        p.style.x.window = Some(0.5);
        let doc = svg_document(&p, 800, 400);
        assert!(doc.contains("<title>Run 3</title>") && doc.contains("stroke=\"#ff0000\"") && doc.contains("stroke-dasharray"), "{doc}");
        assert!(doc.contains(">1e-2<") || doc.contains(">0.01<"), "the second axis is logarithmic: {doc}");
        // the sliding window: the horizontal axis ends at 1.99 s and starts half a second before
        assert!(doc.contains(">1.5<") && !doc.contains(">0.5<"), "{doc}");
        let png = png(&p, 800, 400);
        let img = fluidcraft_post::raster::Image::from_png(&png).unwrap();
        assert_eq!((img.width, img.height), (800, 400));
        // the red line is in the picture
        assert!(img.rgba.chunks(4).any(|c| c[0] > 230 && c[1] < 40 && c[2] < 40), "a red line");
        // hidden: not drawn, but still in the data
        p.style.series.get_mut("Drag force").unwrap().visible = false;
        let img = fluidcraft_post::raster::Image::from_png(&super::png(&p, 800, 400)).unwrap();
        assert!(!img.rgba.chunks(4).any(|c| c[0] > 230 && c[1] < 40 && c[2] < 40), "no red line");
        assert_eq!(data(&p).0, ["Physical time [s]", "Drag force [N]", "Residual [-]"]);
    }

    #[test]
    fn only_a_run_has_a_start_up_to_leave_out() {
        // the suction round a wing section: strongest just behind the nose
        let mut p = plot(vec![series("Pressure coefficient", "", |x| -3.0 * (-20.0 * x).exp())]);
        let of_the_run = ranges(&p).first.unwrap();
        assert!(of_the_run.0 > -0.1, "{of_the_run:?}");
        p.history = false;
        let along = ranges(&p).first.unwrap();
        assert!(along.0 < -3.0, "every point is in view: {along:?}");
    }

    #[test]
    fn locked_ranges_and_log_axes() {
        let mut p = plot(vec![series("Drag force", "N", |t| 100.0 * t)]);
        p.style.y = AxisStyle { min: Some(50.0), max: Some(150.0), ..Default::default() };
        let doc = svg_document(&p, 800, 400);
        assert!(doc.contains(">60<") && doc.contains(">140<") && !doc.contains(">40<") && !doc.contains(">160<"), "{doc}");
        p.style.y = AxisStyle { log: true, format: NumberFormat::Scientific(1), ..Default::default() };
        let doc = svg_document(&p, 800, 400);
        // from 20 N: the first tenth of the run is its start-up, left out of the range
        assert!(doc.contains(">2.0e1<") && doc.contains(">5.0e1<") && doc.contains(">1.0e2<"), "{doc}");
        // a locked range that cannot be drawn is left out: the axis follows its data
        let free = ranges(&plot(vec![series("Drag force", "N", |t| 100.0 * t)])).first;
        for bad in [AxisStyle { min: Some(5.0), max: Some(1.0), ..Default::default() }, AxisStyle { log: true, min: Some(-1.0), ..Default::default() }] {
            p.style.y = bad;
            let r = ranges(&p).first.unwrap();
            if p.style.y.log {
                assert!(r.0 > 0.0, "{r:?}");
            } else {
                assert_eq!(Some(r), free);
            }
        }
    }

    #[test]
    fn the_data_table_has_units_and_quotes() {
        let p = plot(vec![series("Drag force", "N", |t| t), series("Cd, total", "", |t| 2.0 * t)]);
        let csv = data_text(&p, ',');
        assert!(csv.starts_with("Physical time [s],Drag force [N],\"Cd, total [-]\"\n0,0,0\n0.01,0.01,0.02\n"), "{csv}");
        let tsv = data_text(&p, '\t');
        assert!(tsv.starts_with("Physical time [s]\tDrag force [N]\tCd, total [-]\n"), "{tsv}");
        assert_eq!(tsv.lines().count(), 201);
        // series with x values of their own get an x column each
        let mut q = p.clone();
        q.series[1].x.truncate(3);
        q.series[1].y.truncate(3);
        let (head, rows) = data(&q);
        assert_eq!(head, ["Physical time [s] (Drag force)", "Drag force [N]", "Physical time [s] (Cd, total)", "Cd, total [-]"]);
        assert_eq!(rows[5][2], None);
    }

    #[test]
    fn ten_curves_have_ten_colours_and_the_first_six_are_the_old_ones() {
        // a plot with a curve for each surface of a part has more than six: no colour repeats until the eleventh
        for palette in [PALETTE, PALETTE_DARK] {
            for (i, a) in palette.iter().enumerate() {
                assert!(palette.iter().skip(i + 1).all(|b| a != b), "colour {i} appears twice");
            }
        }
        assert_eq!(PALETTE[..6], [[0x1f, 0x6f, 0xeb], [0xd1, 0x42, 0x0b], [0x1a, 0x7f, 0x37], [0x82, 0x50, 0xdf], [0xbf, 0x39, 0x89], [0x0a, 0x7f, 0x8c]]);
        let d = drawn(&plot((0..10).map(|k| series(&format!("Curve {k}"), "N", |t| t)).collect()));
        let colours: Vec<[u8; 3]> = d.iter().map(|x| x.rgb(false)).collect();
        assert!(colours.iter().enumerate().all(|(i, a)| colours.iter().skip(i + 1).all(|b| a != b)), "{colours:?}");
    }

    #[test]
    fn a_curve_that_gets_a_colour_again_is_dashed() {
        // the drag of a car and of its eight surfaces, the side force, and the lift
        let mut p = plot((0..11).map(|k| series(&format!("Curve {k}"), "N", |t| t)).collect());
        let dashed = |p: &Plot| drawn(p).iter().map(|d| d.dashed).collect::<Vec<_>>();
        let last = [vec![false; 10], vec![true]].concat();
        assert_eq!(dashed(&p), last);
        assert_eq!(drawn(&p)[10].rgb(false), PALETTE[0]);
        // its name in the web page has a dashed sample too, and only that one
        let page = svg(&p);
        assert_eq!(page.matches("class=\"sw c0 da\"").count(), 1, "{page}");
        assert_eq!((page.matches(" da\"").count(), page.matches("stroke-dasharray").count()), (1, 1), "{page}");
        // a colour of its own needs no dashes
        p.style.series.insert("Curve 10".into(), SeriesStyle { colour: Some("#123456".into()), ..Default::default() });
        assert_eq!(dashed(&p), vec![false; 11]);
    }
}
