// SPDX-License-Identifier: AGPL-3.0-or-later
//! The page of a study of the wind comfort round buildings ([`fluidcraft_case::wind_comfort`]): a map of the ground
//! with the class of each place, how much of the ground is in each class, the windiest places, the wind of the
//! place as a rose, and what the wind from each direction does there.
//!
//! The classes run from calm to windy, so they are steps of one colour, from light to dark, that people who do not
//! see all colours can order too. Each class has its letter on the map, and danger is hatched.

use crate::html::{self, esc};
use crate::model::{Lang, Stamp};
use crate::plot::{labelled, ticks};
use crate::text::t;
use fluidcraft_case::plotstyle::{colour_hex, AxisStyle};
use fluidcraft_case::wind::WindProfile;
use fluidcraft_case::wind_comfort::{GroundMap, PointWind, WindClass, WindClimate, WindDanger, WindStandard};

/// The wind from one of the directions of a study.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FromDirection {
    /// The bearing it comes from, degrees clockwise from north.
    pub from: f64,
    /// At each point of the map its speed as a share of that over open land at the same height; None in a building.
    pub share: Vec<Option<f32>>,
    /// How far the wind over the second half of the stretch it was measured in is from the first half's, as a share.
    pub drift: Option<f64>,
    /// How many times the flow was looked at.
    pub samples: usize,
}

/// One of the windiest places.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindyPlace {
    /// Its point on the map.
    pub point: usize,
    /// The bearing most of its hard wind comes from.
    pub from: Option<f64>,
}

/// Everything the page of a study shows.
#[derive(Clone, Debug)]
pub struct WindComfortReport {
    pub title: String,
    pub lang: Lang,
    /// The method the flow was solved with, in words.
    pub solver: String,
    /// What the reader must know of it, in words of the page's language.
    pub notes: Vec<String>,
    pub standard: WindStandard,
    /// Whether gusts count beside the mean wind.
    pub gusts: bool,
    /// The height the wind was measured at, m above the ground.
    pub height: f64,
    pub climate: WindClimate,
    /// The wind over the open land round the site, and its speed at the reference height, m/s.
    pub wind: WindProfile,
    pub speed: f64,
    /// The bearing the map's y axis points to, degrees clockwise from north.
    pub y_axis: f64,
    pub map: GroundMap,
    /// What it is like at each point of the map; None in a building.
    pub points: Vec<Option<PointWind>>,
    /// The buildings where the height cuts them, as closed lines, m.
    pub buildings: Vec<Vec<[f64; 2]>>,
    /// The windiest places, the worst first.
    pub windiest: Vec<WindyPlace>,
    /// What it would be like without the buildings.
    pub open_land: Option<PointWind>,
    pub directions: Vec<FromDirection>,
    pub stamp: Stamp,
}

/// The colours of the classes from calm to windy, on a light page and on a dark one: steps of one blue, the windiest
/// the furthest from the page.
pub const CLASS_COLOURS: [[[u8; 3]; 5]; 2] = [
    [[0x84, 0xb9, 0xf3], [0x51, 0x9c, 0xed], [0x23, 0x70, 0xcd], [0x17, 0x57, 0xac], [0x0e, 0x3d, 0x7e]],
    [[0x17, 0x57, 0xac], [0x23, 0x70, 0xcd], [0x33, 0x8c, 0xed], [0x6a, 0xab, 0xf1], [0xb6, 0xd5, 0xf8]],
];

/// The colour danger is hatched in, on both.
pub const RISK_COLOUR: [u8; 3] = [0xdc, 0x3c, 0x3d];

/// The classes' colours as the page's styles name them.
fn class_colours() -> String {
    let vars = |c: &[[u8; 3]; 5]| c.iter().enumerate().map(|(i, c)| format!("--k{i}:{};", colour_hex(*c))).collect::<String>();
    let [light, dark] = &CLASS_COLOURS;
    format!(":root{{{}--risk:{}}}\n@media (prefers-color-scheme:dark){{:root{{{}}}}}", vars(light), colour_hex(RISK_COLOUR), vars(dark))
}

/// The rest of the page's style: the ink on each class, the wind rose's strengths, and the wind against that of open
/// land from calmer to windier.
const STYLE: &str = "
:root{--i0:#0b0b0b;--i1:#fff;--i2:#fff;--i3:#fff;--i4:#fff;
--w0:#eba07f;--w1:#da6222;--w2:#a84200;--w3:#6c2700;--d0:#257de0;--d1:#9dc8f7;--d2:#efefef;--d3:#f6afa8;--d4:#d34544}
@media (prefers-color-scheme:dark){:root{--i0:#fff;--i1:#fff;--i2:#fff;--i3:#0b0b0b;--i4:#0b0b0b;
--w0:#953900;--w1:#cc5200;--w2:#e68c64;--w3:#f4c6b2;--d0:#338ced;--d1:#1757ac;--d2:#383838;--d3:#a02629;--d4:#eb6263}}
th{text-transform:none}svg.map,svg.rose{display:block;width:100%;height:auto}svg.map text,svg.rose text{fill:var(--muted);font-size:12px}
svg .cells{shape-rendering:crispEdges}svg .house{fill:var(--line);stroke:var(--fg);stroke-width:1;vector-effect:non-scaling-stroke}
svg .tickline{stroke:var(--muted);stroke-width:1}svg .hatch{stroke-width:2.5;stroke:var(--risk)}svg .hatch0{stroke-width:4.5;stroke:var(--card)}
svg .arrow{fill:var(--fg)}svg .mark{fill:var(--fg);stroke:var(--card);stroke-width:2}svg.map text.no{fill:var(--bg);font-size:11px;font-weight:700}
svg.map text.north{fill:var(--fg);font-size:13px;font-weight:600}svg.map text.letter{font-size:15px;font-weight:700}
svg .wedge{stroke:var(--card);stroke-width:1.5}svg .ring{fill:none;stroke:var(--line)}
.key{display:inline-block;width:14px;height:14px;border-radius:3px;margin-right:8px;vertical-align:-2px}
.sheet{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:12px}
.two{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:16px;align-items:start}
.many{display:grid;grid-template-columns:repeat(auto-fill,minmax(200px,1fr));gap:12px}.many figure{margin:0}.many figcaption{margin:0 0 4px;color:var(--fg)}
@media print{.many figure,.sheet{break-inside:avoid}}
";

fn say(lang: Lang, en: &'static str, nb: &'static str) -> &'static str {
    match lang {
        Lang::Nb => nb,
        _ => en,
    }
}

/// The words of a class or a danger in `lang`; those of the standards are in English.
fn words(lang: Lang, en: &'static str) -> &'static str {
    if lang != Lang::Nb {
        return en;
    }
    match en {
        "Good for sitting, strolling and walking" => "Godt til å sitte, slentre og gå",
        "Good for strolling and walking, moderate for sitting" => "Godt til å slentre og gå, middels til å sitte",
        "Good for walking, moderate for strolling, poor for sitting" => "Godt til å gå, middels til å slentre, dårlig til å sitte",
        "Moderate for walking, poor for strolling and sitting" => "Middels til å gå, dårlig til å slentre og sitte",
        "Poor for all" => "Dårlig til alt",
        "Sitting" => "Sitte",
        "Sitting often" => "Sitte ofte",
        "Sitting now and then" => "Sitte av og til",
        "Standing" => "Stå",
        "Strolling" => "Slentre",
        "Walking" => "Gå",
        "Walking with an errand" => "Gå med et ærend",
        "Uncomfortable" => "Ubehagelig",
        "Limited risk" => "Begrenset risiko",
        "Dangerous" => "Farlig",
        "Unsafe for the frail and for cyclists" => "Utrygt for skrøpelige og syklister",
        "Unsafe for all" => "Utrygt for alle",
        "Unsafe" => "Utrygt",
        _ => en,
    }
}

/// The share of the time a speed is passed in class `i` of `classes`, in words.
pub fn limit(lang: Lang, classes: &[WindClass], i: usize) -> String {
    let c = &classes[i];
    if c.share.is_finite() {
        return match lang {
            Lang::Nb => format!("over {} m/s mindre enn {} % av tiden", num_short(c.speed), num_short(100.0 * c.share)),
            _ => format!("above {} m/s less than {} % of the time", num_short(c.speed), num_short(100.0 * c.share)),
        };
    }
    let before = i.checked_sub(1).map_or(0.0, |j| classes[j].share);
    often(lang, c.speed, before)
}

fn often(lang: Lang, speed: f64, share: f64) -> String {
    match lang {
        Lang::Nb => format!("over {} m/s {} % av tiden eller mer", num_short(speed), num_short(100.0 * share)),
        _ => format!("above {} m/s {} % of the time or more", num_short(speed), num_short(100.0 * share)),
    }
}

/// A number without the zeros at its end: "2.5", "5", "0.023".
fn num_short(v: f64) -> String {
    let s = format!("{v:.4}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// The names of the sixteen winds.
fn compass(lang: Lang, bearing: f64) -> &'static str {
    const EN: [&str; 16] = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"];
    const NB: [&str; 16] = ["N", "NNØ", "NØ", "ØNØ", "Ø", "ØSØ", "SØ", "SSØ", "S", "SSV", "SV", "VSV", "V", "VNV", "NV", "NNV"];
    let i = (bearing.rem_euclid(360.0) / 22.5).round() as usize % 16;
    if lang == Lang::Nb {
        NB[i]
    } else {
        EN[i]
    }
}

/// "240° (WSW)".
pub fn bearing(lang: Lang, b: f64) -> String {
    format!("{}° ({})", num_short(b), compass(lang, b))
}

// ---------------------------------------------------------------- the maps

/// The squares of a map in each of `n` classes as one line for each class, in squares from the upper left corner:
/// neighbours in a row are one rectangle. Every `step`-th point is drawn.
fn squares(map: &GroundMap, step: usize, n: usize, class: impl Fn(usize) -> Option<usize>) -> Vec<String> {
    let mut path = vec![String::new(); n];
    let [nx, ny] = map.count.map(|c| c.div_ceil(step));
    for row in 0..ny {
        let y = ny - 1 - row;
        let of = |x: usize| class(y * step * map.count[0] + x * step);
        let mut x = 0;
        while x < nx {
            let c = of(x);
            let end = (x + 1..nx).find(|i| of(*i) != c).unwrap_or(nx);
            if let Some(c) = c {
                path[c] += &format!("M{x} {row}h{0}v1h-{0}z", end - x);
            }
            x = end;
        }
    }
    path
}

/// The class of each point, and for one in a building the class beside it: the squares then go on under the walls, which are
/// drawn over them, and nothing of the page shows in between.
fn under_the_walls<'a>(map: &'a GroundMap, step: usize, class: impl Fn(usize) -> Option<usize> + 'a) -> impl Fn(usize) -> Option<usize> + 'a {
    let [nx, ny] = map.count;
    move |i| {
        let (x, y) = (i % nx, i / nx);
        let beside = [(x >= step).then(|| i - step), (x + step < nx).then(|| i + step), (y >= step).then(|| i - step * nx), (y + step < ny).then(|| i + step * nx)];
        class(i).or_else(|| beside.into_iter().flatten().find_map(&class))
    }
}

/// The buildings as one line in the squares of [`squares`].
fn houses(r: &WindComfortReport, step: usize) -> String {
    let ny = r.map.count[1].div_ceil(step) as f64;
    let side = r.map.spacing * step as f64;
    let mut path = String::new();
    for line in &r.buildings {
        for (i, p) in line.iter().enumerate() {
            let x = (p[0] - r.map.first[0]) / side + 0.5;
            let y = ny - 0.5 - (p[1] - r.map.first[1]) / side;
            path += &format!("{}{x:.2} {y:.2}", if i == 0 { "M" } else { "L" });
        }
        path += "z";
    }
    path
}

/// For each of `n` classes the point furthest from the points of other classes, from the map's edge and from `marks`,
/// with how far that is in points: where its letter goes.
fn middles(map: &GroundMap, n: usize, class: &dyn Fn(usize) -> Option<usize>, marks: &[usize]) -> Vec<Option<(usize, usize)>> {
    let [nx, ny] = map.count;
    let same = |i: usize, j: usize| class(i) == class(j) && !marks.contains(&j);
    let mut far = vec![0usize; map.len()];
    for i in (0..map.len()).filter(|i| class(*i).is_some() && !marks.contains(i)) {
        let (x, y) = (i % nx, i / nx);
        far[i] = 1 + if x > 0 && y > 0 { [i - 1, i - nx].map(|j| if same(i, j) { far[j] } else { 0 }).into_iter().min().unwrap_or(0) } else { 0 };
    }
    for i in (0..map.len()).rev().filter(|i| class(*i).is_some() && !marks.contains(i)) {
        let (x, y) = (i % nx, i / nx);
        let after = if x + 1 < nx && y + 1 < ny { [i + 1, i + nx].map(|j| if same(i, j) { far[j] } else { 0 }).into_iter().min().unwrap_or(0) } else { 0 };
        far[i] = far[i].min(1 + after);
    }
    let mut best = vec![None; n];
    for (i, f) in far.iter().enumerate().filter(|(_, f)| **f > 0) {
        if let Some(b) = class(i).and_then(|c| best.get_mut(c)) {
            if b.is_none_or(|(_, g)| *f > g) {
                *b = Some((i, *f));
            }
        }
    }
    best
}

/// An arrow of `long` pixels round (`x`, `y`) that points `turned` degrees clockwise from up.
fn arrow(x: f64, y: f64, long: f64, turned: f64) -> String {
    let h = 0.5 * long;
    format!("<path class=\"arrow\" transform=\"translate({x:.1} {y:.1}) rotate({turned:.1})\" d=\"M0 {:.1}L5 {:.1}L1 {:.1}L1 {h:.1}L-1 {h:.1}L-1 {:.1}L-5 {:.1}z\"/>", -h, -h + 10.0, -h + 8.0, -h + 8.0, -h + 10.0)
}

/// The map of the classes, and how wide it is at most, in pixels.
fn map(r: &WindComfortReport) -> (String, f64) {
    let lang = r.lang;
    let classes = r.standard.classes();
    let [nx, ny] = r.map.count.map(|c| c as f64);
    let cell = (800.0 / nx).min(680.0 / ny);
    let (w, h) = (nx * cell, ny * cell);
    let (left, top) = (52.0, 10.0);
    let (wide, high) = (left + w + 44.0, top + h + 44.0);
    let class = |i: usize| r.points[i].map(|p| p.class);
    let mut o = format!(
        "<svg class=\"map\" viewBox=\"0 0 {wide:.0} {high:.0}\" style=\"max-width:{wide:.0}px\" role=\"img\" aria-label=\"{}\">\
         <defs><clipPath id=\"ground\"><rect width=\"{nx}\" height=\"{ny}\"/></clipPath>",
        say(lang, "Map of the classes of wind comfort", "Kart over klassene for vindkomfort")
    );
    // each danger has lines of its own, closer together the worse it is
    for (i, _) in r.standard.dangers().iter().enumerate() {
        let (gap, turn) = if i == 0 { (12, 45) } else { (7, 135) };
        let mid = 0.5 * f64::from(gap);
        o += &format!(
            "<pattern id=\"risk{i}\" width=\"{gap}\" height=\"{gap}\" patternUnits=\"userSpaceOnUse\" patternTransform=\"rotate({turn})\">\
             <path class=\"hatch0\" d=\"M{mid} 0v{gap}\"/><path class=\"hatch\" d=\"M{mid} 0v{gap}\"/></pattern>"
        );
    }
    o += "</defs>";
    let at = format!("transform=\"translate({left} {top}) scale({cell:.5})\"");
    o += &format!("<g {at} clip-path=\"url(#ground)\"><g class=\"cells\">");
    for (i, (path, c)) in squares(&r.map, 1, classes.len(), under_the_walls(&r.map, 1, class)).iter().zip(classes).enumerate() {
        if !path.is_empty() {
            o += &format!("<path style=\"fill:var(--k{i})\" d=\"{path}\"><title>{}: {}</title></path>", c.name, words(lang, c.good_for));
        }
    }
    o += &format!("</g><path class=\"house\" d=\"{}\"/></g>", houses(r, 1));
    // (the lines are drawn in pixels, so they are as wide on every map)
    for (i, (path, d)) in squares(&r.map, 1, r.standard.dangers().len(), |p| r.points[p].and_then(|p| p.danger)).iter().zip(r.standard.dangers()).enumerate() {
        if !path.is_empty() {
            o += &format!("<path style=\"fill:url(#risk{i})\" d=\"{}\"><title>{}</title></path>", in_pixels(path, left, top, cell), words(lang, d.what));
        }
    }
    // the frame with metres along it
    o += &format!("<rect class=\"frame\" x=\"{left}\" y=\"{top}\" width=\"{w:.1}\" height=\"{h:.1}\"/>");
    let lo = r.map.first.map(|v| v - 0.5 * r.map.spacing);
    let hi = [0, 1].map(|a| lo[a] + r.map.count[a] as f64 * r.map.spacing);
    let bottom = top + h;
    let round = |lo: f64, hi: f64, n: usize| labelled(ticks(lo, hi, n), &AxisStyle::default());
    for (v, label) in round(lo[0], hi[0], 8) {
        let x = left + (v - lo[0]) / r.map.spacing * cell;
        o += &format!("<path class=\"tickline\" d=\"M{x:.1} {bottom:.1}v4\"/><text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{label}</text>", bottom + 17.0);
    }
    for (v, label) in round(lo[1], hi[1], (h / 80.0).max(2.0) as usize) {
        let y = bottom - (v - lo[1]) / r.map.spacing * cell;
        o += &format!("<path class=\"tickline\" d=\"M{left} {y:.1}h-4\"/><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{label}</text>", left - 7.0, y + 4.0);
    }
    o += &format!("<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">x (m)</text>", left + 0.5 * w, bottom + 36.0);
    o += &format!("<text transform=\"translate(12 {:.1}) rotate(-90)\" text-anchor=\"middle\">y (m)</text>", top + 0.5 * h);
    // north
    let (cx, cy) = (left + w + 23.0, top + 34.0);
    let up = (-r.y_axis).to_radians();
    o += &arrow(cx, cy, 30.0, -r.y_axis);
    o += &format!("<text class=\"north\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">N</text>", cx + 26.0 * up.sin(), cy - 26.0 * up.cos() + 4.5);
    // the letters of the classes and the numbers of the windiest places
    let place = |i: usize| [left + ((i % r.map.count[0]) as f64 + 0.5) * cell, bottom - ((i / r.map.count[0]) as f64 + 0.5) * cell];
    let marks: Vec<usize> = r.windiest.iter().map(|w| w.point).collect();
    for (i, m) in middles(&r.map, classes.len(), &class, &marks).into_iter().enumerate() {
        if let Some((p, _)) = m.filter(|(_, far)| *far as f64 * cell >= 13.0) {
            let [x, y] = place(p);
            o += &format!("<text class=\"letter\" style=\"fill:var(--i{i})\" x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", y + 5.5, classes[i].name);
        }
    }
    for (n, m) in marks.iter().enumerate().rev() {
        let [x, y] = place(*m);
        o += &format!("<circle class=\"mark\" cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"9\"/><text class=\"no\" x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>", y + 4.0, n + 1);
    }
    (o + "</svg>", wide)
}

/// A line of [`squares`] in pixels.
fn in_pixels(path: &str, left: f64, top: f64, cell: f64) -> String {
    let mut o = String::with_capacity(2 * path.len());
    for piece in path.split_inclusive('z').filter_map(|p| p.strip_prefix('M')).filter_map(|p| p.strip_suffix('z')) {
        let mut n = piece.split(['h', 'v', ' ']).filter_map(|v| v.parse::<f64>().ok());
        if let (Some(x), Some(y), Some(w)) = (n.next(), n.next(), n.next()) {
            o += &format!("M{:.1} {:.1}h{:.1}v{cell:.1}h{:.1}z", left + x * cell, top + y * cell, w * cell, -w * cell);
        }
    }
    o
}

// ---------------------------------------------------------------- the wind of the place

/// The strengths a wind rose tells apart: up to these speeds, m/s, and above the last.
const STRENGTHS: [f64; 3] = [3.0, 6.0, 10.0];

fn strength(lang: Lang, i: usize) -> String {
    match i {
        0 => format!("{} {} m/s", say(lang, "under", "under"), num_short(STRENGTHS[0])),
        i if i < STRENGTHS.len() => format!("{} {} {} m/s", num_short(STRENGTHS[i - 1]), say(lang, "to", "til"), num_short(STRENGTHS[i])),
        _ => format!("{} {} m/s", say(lang, "over", "over"), num_short(STRENGTHS[STRENGTHS.len() - 1])),
    }
}

/// The wind rose of the place, north up: how much of the time the wind comes from each direction, and how strong it is.
fn rose(r: &WindComfortReport) -> String {
    let (lang, c) = (r.lang, &r.climate);
    let (cx, cy, radius) = (170.0, 160.0, 126.0);
    let most = c.sectors.iter().map(|s| s.percent).fold(0.0, f64::max);
    let rings: Vec<(f64, String)> = labelled(ticks(0.0, 1.05 * most.max(1e-6), 3), &AxisStyle::default()).into_iter().filter(|r| r.0 > 0.0).collect();
    let scale = radius / rings.last().map_or(0.0, |r| r.0).max(most).max(1e-6);
    let at = |bearing: f64, d: f64| [cx + d * bearing.to_radians().sin(), cy - d * bearing.to_radians().cos()];
    let mut o = format!("<svg class=\"rose\" viewBox=\"0 0 340 320\" style=\"max-width:340px\" role=\"img\" aria-label=\"{}\">", say(lang, "Wind rose", "Vindrose"));
    for (v, _) in &rings {
        o += &format!("<circle class=\"ring\" cx=\"{cx}\" cy=\"{cy}\" r=\"{:.1}\"/>", v * scale);
    }
    let half = (0.46 * 360.0 / c.sectors.len().max(1) as f64).min(20.0);
    for s in c.sectors.iter().filter(|s| s.percent > 0.0) {
        let mut inner = 0.0;
        for i in 0..=STRENGTHS.len() {
            let above = |i: usize| STRENGTHS.get(i).map_or(0.0, |v| s.above(*v));
            let part = s.percent * (if i == 0 { 1.0 } else { above(i - 1) } - above(i));
            let outer = inner + part * scale;
            // (a sliver thinner than the gap between two pieces is left out)
            if part * scale > 0.75 {
                let [a, b, d, e] = [at(s.from - half, inner), at(s.from - half, outer), at(s.from + half, outer), at(s.from + half, inner)];
                o += &format!(
                    "<path class=\"wedge\" style=\"fill:var(--w{i})\" d=\"M{:.1} {:.1}L{:.1} {:.1}A{outer:.1} {outer:.1} 0 0 1 {:.1} {:.1}L{:.1} {:.1}A{inner:.1} {inner:.1} 0 0 0 {:.1} {:.1}z\"><title>{}: {} {:.1} %</title></path>",
                    a[0], a[1], b[0], b[1], d[0], d[1], e[0], e[1], a[0], a[1], bearing(lang, s.from), strength(lang, i), part
                );
            }
            inner = outer;
        }
    }
    // the rings' figures where the wind seldom comes from
    let calm = c.sectors.iter().min_by(|a, b| a.percent.total_cmp(&b.percent)).map_or(45.0, |s| s.from);
    for (v, label) in &rings {
        let [x, y] = at(calm, v * scale);
        o += &format!("<text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{label} %</text>", y + 4.0);
    }
    for b in [0.0, 90.0, 180.0, 270.0] {
        let [x, y] = at(b, radius + 16.0);
        o += &format!("<text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\" style=\"font-weight:600;fill:var(--fg)\">{}</text>", y + 4.5, compass(lang, b));
    }
    o += "</svg><div class=\"legend\">";
    for i in 0..=STRENGTHS.len() {
        o += &format!("<span><span class=\"key\" style=\"background:var(--w{i})\"></span>{}</span>", strength(lang, i));
    }
    o + "</div>"
}

// ---------------------------------------------------------------- the directions

/// The steps the wind against that of open land is drawn in: below these shares, and above the last.
const STEPS: [f32; 4] = [0.4, 0.8, 1.2, 1.6];

/// At most so many points along a side of the small maps.
const SMALL: usize = 110;

/// The small maps: the wind from each direction against that over open land.
fn directions(r: &WindComfortReport) -> String {
    let lang = r.lang;
    let step = r.map.count.iter().max().map_or(1, |n| n.div_ceil(SMALL));
    let [nx, ny] = r.map.count.map(|c| c.div_ceil(step) as f64);
    let cell = 200.0 / nx.max(ny);
    let (w, h) = (nx * cell, ny * cell);
    let house = houses(r, step);
    let words = [
        say(lang, "under 40 %", "under 40 %"),
        say(lang, "40 to 80 %", "40 til 80 %"),
        say(lang, "80 to 120 %: as on open land", "80 til 120 %: som i åpent land"),
        say(lang, "120 to 160 %", "120 til 160 %"),
        say(lang, "over 160 %", "over 160 %"),
    ];
    let mut o = String::from("<div class=\"legend\" style=\"margin-bottom:10px\">");
    for (i, w) in words.iter().enumerate() {
        o += &format!("<span><span class=\"key\" style=\"background:var(--d{i})\"></span>{w}</span>");
    }
    o += "</div><div class=\"many\">";
    for (n, d) in r.directions.iter().enumerate() {
        let class = |i: usize| d.share.get(i).copied().flatten().map(|v| STEPS.iter().position(|s| v < *s).unwrap_or(STEPS.len()));
        let blows = d.from + 180.0 - r.y_axis;
        o += &format!(
            "<figure><figcaption>{}</figcaption><svg class=\"map\" viewBox=\"-1 -1 {:.0} {:.0}\" role=\"img\" aria-label=\"{}\"><defs><clipPath id=\"g{n}\"><rect width=\"{nx}\" height=\"{ny}\"/></clipPath></defs>\
             <g transform=\"scale({cell:.4})\" clip-path=\"url(#g{n})\"><g class=\"cells\">",
            bearing(lang, d.from),
            w + 2.0,
            h + 2.0,
            say(lang, "Map of the wind from this direction", "Kart over vinden fra denne retningen")
        );
        for (i, path) in squares(&r.map, step, STEPS.len() + 1, under_the_walls(&r.map, step, class)).iter().enumerate().filter(|(_, p)| !p.is_empty()) {
            o += &format!("<path style=\"fill:var(--d{i})\" d=\"{path}\"/>");
        }
        o += &format!("</g><path class=\"house\" d=\"{house}\"/></g><rect class=\"frame\" width=\"{w:.1}\" height=\"{h:.1}\"/>");
        // the arrow comes in from the side the wind blows from
        let away = [blows.to_radians().sin(), -blows.to_radians().cos()];
        let reach = 0.5 * w.min(h) - 20.0;
        o += &arrow(0.5 * w - away[0] * reach, 0.5 * h - away[1] * reach, 30.0, blows);
        o += "</svg></figure>";
    }
    o + "</div>"
}

// ---------------------------------------------------------------- the page

/// The share of the points `of` holds for, %.
fn percent(points: &[Option<PointWind>], of: impl Fn(&PointWind) -> bool) -> f64 {
    let known = points.iter().flatten().count().max(1);
    100.0 * points.iter().flatten().filter(|p| of(p)).count() as f64 / known as f64
}

/// The study as an HTML page: the map and how much of the ground is in each class first, then the windiest places,
/// the wind of the place, and the directions.
pub fn render(r: &WindComfortReport) -> String {
    let lang = r.lang;
    let classes = r.standard.classes();
    let dangers = r.standard.dangers();
    let mut o = html::head(&r.title, lang).replacen("</style>", &format!("{}{STYLE}</style>", class_colours()), 1);
    o += &format!(
        "<h1>{}</h1><p class=\"muted small\">{} · {} {} · {}</p>",
        esc(&r.title),
        say(lang, "Wind comfort for people on foot", "Vindkomfort for fotgjengere"),
        html::software_attribution(&r.stamp.software),
        esc(&r.stamp.version),
        esc(&r.stamp.generated)
    );

    // the answer in a sentence
    let shares: Vec<f64> = (0..classes.len()).map(|i| percent(&r.points, |p| p.class == i)).collect();
    let danger = percent(&r.points, |p| p.danger.is_some());
    if let Some((i, v)) = shares.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)) {
        let part = match *v {
            100.0 => say(lang, "All of the ground", "Hele bakken").to_string(),
            v if v >= 99.5 => say(lang, "Almost all of the ground", "Nesten hele bakken").to_string(),
            v if v >= 50.0 => format!("{} ({v:.0} %)", say(lang, "Most of the ground", "Mest av bakken")),
            v => format!("{} ({v:.0} %)", say(lang, "The largest part of the ground", "Den største delen av bakken")),
        };
        let most = format!("{part} {} {}: {}.", say(lang, "is in class", "er i klasse"), classes[i].name, lower(words(lang, classes[i].good_for)));
        let risk = if danger > 0.0 {
            match lang {
                Lang::Nb => format!(" På {} % av den er vinden så sterk at det kan være farlig.", small_share(danger)),
                _ => format!(" On {} % of it the wind is strong enough to be a danger.", small_share(danger)),
            }
        } else {
            say(lang, " Nowhere is the wind strong enough to be a danger.", " Ingen steder er vinden så sterk at den er farlig.").to_string()
        };
        o += &format!("<p>{most}{risk}</p>");
    }
    let card = |k: &str, v: &str| format!("<div class=\"card\"><div class=\"k\">{k}</div><div class=\"v\">{v}</div></div>");
    o += "<div class=\"cards\">";
    o += &card(say(lang, "Standard", "Standard"), r.standard.label());
    o += &card(say(lang, "Height above the ground", "Høyde over bakken"), &format!("{} m", num_short(r.height)));
    o += &card(say(lang, "Mean wind of the place", "Middelvind på stedet"), &format!("{:.1} m/s", r.climate.mean()));
    o += &card(say(lang, "Wind directions run", "Vindretninger kjørt"), &r.directions.len().to_string());
    o += "</div>";

    // the map with its key
    let (map, wide) = map(r);
    o += &format!("<h2>{}</h2><div class=\"sheet\" style=\"max-width:{:.0}px\">{map}</div>", say(lang, "Comfort on the ground", "Komforten på bakken"), wide + 26.0);
    let area = r.map.spacing * r.map.spacing * r.points.iter().flatten().count() as f64;
    let size = |share: f64| format!("{:.0} m²", 0.01 * share * area);
    o += &format!(
        "<div class=\"wrap\" style=\"margin-top:12px\"><table><tr><th>{}</th><th>{}</th><th>{}</th><th class=\"n\">{}</th><th class=\"n\">{}</th></tr>",
        say(lang, "Class", "Klasse"),
        say(lang, "What the place is good for", "Hva stedet egner seg til"),
        say(lang, "Limit", "Grense"),
        say(lang, "Share of the ground", "Del av bakken"),
        say(lang, "Area", "Areal")
    );
    for (i, c) in classes.iter().enumerate() {
        o += &format!(
            "<tr><td><span class=\"key\" style=\"background:var(--k{i})\"></span><b>{}</b></td><td>{}</td><td>{}</td><td class=\"n\">{} %</td><td class=\"n\">{}</td></tr>",
            c.name,
            words(lang, c.good_for),
            limit(lang, classes, i),
            small_share(shares[i]),
            size(shares[i])
        );
    }
    for (i, d) in dangers.iter().enumerate() {
        let v = percent(&r.points, |p| p.danger == Some(i));
        o += &format!("<tr><td>{}</td><td>{}</td><td>{}</td><td class=\"n\">{} %</td><td class=\"n\">{}</td></tr>", hatch_key(i), words(lang, d.what), danger_limit(lang, dangers, i), small_share(v), size(v));
    }
    o += "</table></div>";

    // the windiest places
    let passed = classes[0].speed;
    o += &format!("<h2>{}</h2>", say(lang, "The windiest places", "De mest vindutsatte stedene"));
    o += &format!(
        "<p class=\"muted small\">{}</p><div class=\"wrap\"><table><tr><th>{}</th><th class=\"n\">x (m)</th><th class=\"n\">y (m)</th><th>{}</th><th class=\"n\">{} {} m/s</th><th class=\"n\">{}</th><th class=\"n\">{}</th><th>{}</th><th>{}</th></tr>",
        say(lang, "The numbers are on the map. The last row is the same land without the buildings.", "Numrene står på kartet. Siste rad er det samme landet uten byggene."),
        say(lang, "No.", "Nr."),
        say(lang, "Class", "Klasse"),
        say(lang, "Time above", "Tid over"),
        num_short(passed),
        say(lang, "Passed 5 % of the time", "Passeres 5 % av tiden"),
        say(lang, "Mean wind", "Middelvind"),
        say(lang, "Hard wind mostly from", "Hard vind mest fra"),
        say(lang, "Danger", "Fare")
    );
    let row = |name: &str, at: Option<[f64; 2]>, p: &PointWind, from: Option<f64>| {
        let [x, y] = at.map_or(["".into(), "".into()], |p| p.map(num_short));
        format!(
            "<tr><td>{name}</td><td class=\"n\">{x}</td><td class=\"n\">{y}</td><td><span class=\"key\" style=\"background:var(--k{})\"></span>{}</td><td class=\"n\">{} %</td><td class=\"n\">{:.1} m/s</td><td class=\"n\">{:.1} m/s</td><td>{}</td><td>{}</td></tr>",
            p.class,
            classes[p.class].name,
            small_share(p.percent),
            p.strong,
            p.mean,
            from.map_or(String::new(), |b| bearing(lang, b)),
            p.danger.map_or("", |d| words(lang, dangers[d].what))
        )
    };
    for (n, w) in r.windiest.iter().enumerate() {
        if let Some(p) = &r.points[w.point] {
            o += &row(&(n + 1).to_string(), Some(r.map.point(w.point)), p, w.from);
        }
    }
    if let Some(p) = &r.open_land {
        o += &row(say(lang, "Open land", "Åpent land"), None, p, None);
    }
    o += "</table></div>";

    // the wind of the place
    o += &format!("<h2>{}</h2>", say(lang, "The wind of the place", "Vinden på stedet"));
    let place = if r.climate.place.is_empty() { String::new() } else { format!("{}. ", esc(&r.climate.place)) };
    o += &match lang {
        Lang::Nb => format!(
            "<p>{place}Vinden er målt {} m over bakken der ruhetslengden er {} m. Der er det vindstille {} % av tiden.</p>",
            num_short(r.climate.height),
            num_short(r.climate.roughness_length),
            small_share(r.climate.calm)
        ),
        _ => format!(
            "<p>{place}The wind is measured {} m above ground with a roughness length of {} m. It is calm there {} % of the time.</p>",
            num_short(r.climate.height),
            num_short(r.climate.roughness_length),
            small_share(r.climate.calm)
        ),
    };
    o += &format!("<div class=\"two\"><div class=\"sheet\">{}</div><div class=\"wrap\"><table>", rose(r));
    o += &format!(
        "<tr><th>{}</th><th class=\"n\">{}</th><th class=\"n\">{}</th></tr>",
        say(lang, "Wind from", "Vind fra"),
        say(lang, "Share of the time", "Del av tiden"),
        say(lang, "Mean speed", "Middelhastighet")
    );
    for s in &r.climate.sectors {
        o += &format!("<tr><td>{}</td><td class=\"n\">{:.1} %</td><td class=\"n\">{:.1} m/s</td></tr>", bearing(lang, s.from), s.percent, if s.percent > 0.0 { s.mean() } else { 0.0 });
    }
    o += "</table></div></div>";

    // the directions
    o += &format!("<h2>{}</h2><p class=\"muted small\">{}</p>", say(lang, "The wind from each direction", "Vinden fra hver retning"), say(lang, "The speed at each place against that over open land at the same height. The arrow is the wind.", "Farten på hvert sted mot farten i åpent land i samme høyde. Pilen er vinden."));
    o += &directions(r);

    // how it was found
    o += &format!("<h2>{}</h2><ul>", say(lang, "How this was found", "Slik er dette funnet"));
    let profile = format!("{} m/s, {} m, {} m", num_short(r.speed), num_short(r.wind.reference_height), num_short(r.wind.roughness_length));
    let samples = r.directions.iter().map(|d| d.samples).min().unwrap_or(0);
    let drift = r.directions.iter().filter_map(|d| d.drift).fold(None, |a: Option<f64>, d| Some(a.map_or(d, |a| a.max(d))));
    let mut points: Vec<String> = vec![];
    match lang {
        Lang::Nb => {
            points.push("Strømningen rundt byggene er kjørt én gang for hver vindretning. Rundt skarpe kanter ser den lik ut ved alle hastigheter, så farten i et punkt er en fast del av vinden på værstasjonen.".into());
            points.push(format!("Løser: {}.", esc(&r.solver)));
            points.push(format!("Vinden inn i modellen (hastighet, referansehøyde, ruhetslengde): {profile}."));
            points.push(format!("Vinden er middelet over siste halvdel av hver kjøring, av minst {samples} bilder av strømningen.{}", drift.map_or(String::new(), |d| format!(" De to halvdelene av den skiller {:.1} % på det meste.", 100.0 * d))));
            points.push(match r.gusts {
                true => "Vindkast teller med: der middelvinden og 3,5 standardavvik, delt på 1,85, er mer enn middelvinden, er det den vinden stedet har (vindkastets ekvivalente middelvind, som i retningslinjene til City of London). Kartene for hver retning viser middelvinden. Bakken er flat.",
                false => "Bare middelvinden over en time er med. Vindkast er det ikke, og ved hjørner og mellom bygg kan de være det folk merker mest. Bakken er flat.",
            }.into());
        }
        _ => {
            points.push("The flow round the buildings was run once for each direction of the wind. Round sharp edges it looks the same at every speed, so the speed at a point is a fixed share of the wind at the weather station.".into());
            points.push(format!("Solver: {}.", esc(&r.solver)));
            points.push(format!("The wind that enters the model (speed, reference height, roughness length): {profile}."));
            points.push(format!("The wind is the mean over the last half of each run, of at least {samples} pictures of the flow.{}", drift.map_or(String::new(), |d| format!(" The two halves of that part are {:.1} % apart at most.", 100.0 * d))));
            points.push(match r.gusts {
                true => "Gusts count: where the mean wind and 3.5 standard deviations, divided by 1.85, is more than the mean wind, that is the wind of the place (the gust-equivalent mean, as in the guidelines of the City of London). The maps of each direction show the mean wind. The ground is flat.",
                false => "Only the mean wind of an hour is in it. Gusts are not, and at corners and between buildings they can be what people notice most. The ground is flat.",
            }.into());
        }
    }
    points.extend(r.notes.iter().map(|n| esc(n)));
    o += &points.iter().map(|p| format!("<li>{p}</li>")).collect::<String>();
    o += &format!("</ul><p class=\"muted small\">{}: <code>{}</code></p>", t(lang, "input_hash"), esc(&r.stamp.input_hash));
    o += html::FOOT;
    o
}

/// The hatching of a danger as the table's key.
fn hatch_key(i: usize) -> String {
    let (gap, turn) = if i == 0 { (9, "45deg") } else { (5, "-45deg") };
    format!("<span class=\"key\" style=\"border:1px solid var(--risk);background:repeating-linear-gradient({turn},var(--risk) 0 2px,transparent 2px {gap}px)\"></span>")
}

/// How often it blows so hard in a danger, and not so often as in the next.
pub fn danger_limit(lang: Lang, dangers: &[WindDanger], i: usize) -> String {
    let d = &dangers[i];
    match dangers.get(i + 1).filter(|n| n.speed == d.speed) {
        Some(n) => match lang {
            Lang::Nb => format!("over {} m/s {} til {} % av tiden", num_short(d.speed), num_short(100.0 * d.share), num_short(100.0 * n.share)),
            _ => format!("above {} m/s {} to {} % of the time", num_short(d.speed), num_short(100.0 * d.share), num_short(100.0 * n.share)),
        },
        None => often(lang, d.speed, d.share),
    }
}

/// A share that may be small, or nearly all, %: "0", "0.042", "12.3", "99.958", "100".
pub fn small_share(v: f64) -> String {
    match v {
        v if v <= 0.0 || v >= 100.0 => num_short(v.clamp(0.0, 100.0)),
        v if v.min(100.0 - v) < 0.1 => num_short((1e3 * v).round().clamp(1.0, 99_999.0) / 1e3),
        v => format!("{v:.1}"),
    }
}

/// `s` as it goes on in a sentence.
fn lower(s: &str) -> String {
    let mut c = s.chars();
    c.next().map_or(String::new(), |f| f.to_lowercase().chain(c).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::wind_comfort::WindSector;

    /// A block of 20 × 10 m in the middle of a map of 60 × 40 m, with the classes in rings round it.
    fn study(standard: WindStandard) -> WindComfortReport {
        let map = GroundMap { first: [-30.0, -20.0], spacing: 1.0, count: [61, 41] };
        let climate = WindClimate {
            place: "Test town & sea".into(),
            height: 10.0,
            roughness_length: 0.03,
            calm: 4.0,
            sectors: (0..8).map(|i| WindSector { from: 45.0 * i as f64, percent: if i == 5 { 26.0 } else { 10.0 }, scale: 4.0 + i as f64, shape: 2.0 }).collect(),
        };
        let share = |i: usize| {
            let [x, y] = map.point(i);
            (x.abs() > 10.0 || y.abs() > 5.0).then(|| 0.25 + 0.05 * (x.abs() - 10.0).max(y.abs() - 5.0))
        };
        let points: Vec<_> = (0..map.len()).map(|i| share(i).map(|s| climate.judge(standard, |_| s))).collect();
        let open_land = Some(climate.judge(standard, |_| 0.7));
        WindComfortReport {
            title: "Block <one>".into(),
            lang: Lang::En,
            solver: "Finite volume RANS, steady, k-ω SST".into(),
            notes: vec!["A note.".into()],
            standard,
            gusts: standard.counts_gusts(),
            height: standard.height(),
            climate,
            wind: WindProfile { reference_height: 10.0, roughness_length: 0.1, ground: None, gusts: None },
            speed: 8.0,
            y_axis: 30.0,
            map,
            points,
            buildings: vec![vec![[-10.0, -5.0], [10.0, -5.0], [10.0, 5.0], [-10.0, 5.0]]],
            windiest: vec![WindyPlace { point: 0, from: Some(225.0) }, WindyPlace { point: map.len() - 1, from: None }],
            open_land,
            directions: (0..8).map(|i| FromDirection { from: 45.0 * i as f64, share: (0..map.len()).map(|i| share(i).map(|s| 1.4 * s as f32)).collect(), drift: Some(0.01 * i as f64), samples: 12 }).collect(),
            stamp: Stamp { version: "1.2.3".into(), input_hash: "abc".into(), ..Default::default() },
        }
    }

    /// The squares a line of [`squares`] covers.
    fn covered(path: &str) -> Vec<[usize; 2]> {
        path.split('z')
            .filter(|p| !p.is_empty())
            .flat_map(|p| {
                let n: Vec<usize> = p.trim_start_matches('M').split(['h', 'v', ' ']).filter_map(|v| v.parse().ok()).collect();
                (0..n[2]).map(move |i| [n[0] + i, n[1]])
            })
            .collect()
    }

    #[test]
    fn every_point_of_the_map_is_in_the_square_of_its_class() {
        let r = study(WindStandard::Nen8100);
        let paths = squares(&r.map, 1, 5, |i| r.points[i].map(|p| p.class));
        let mut seen = 0;
        for (c, path) in paths.iter().enumerate() {
            for [x, row] in covered(path) {
                // (the first row is the furthest north on the map)
                assert_eq!(r.points[(40 - row) * 61 + x].unwrap().class, c);
                seen += 1;
            }
        }
        assert_eq!(seen, r.points.iter().flatten().count());
        // the small maps leave points out, not places
        let small = squares(&r.map, 3, 1, |i| r.points[i].map(|_| 0));
        assert!(covered(&small[0]).iter().all(|[x, row]| *x < 21 && *row < 14));
        assert_eq!(in_pixels("M2 1h3v1h-3z", 10.0, 5.0, 4.0), "M18.0 9.0h12.0v4.0h-12.0z");
    }

    /// The squares go on for one point under the walls of a building, with the class that is outside there.
    #[test]
    fn no_gap_is_left_beside_a_wall() {
        let map = GroundMap { first: [0.0, 0.0], spacing: 1.0, count: [9, 7] };
        // a building from 3 to 5 and 2 to 4, with another class on each side of its middle
        let class = |i: usize| (!((3..=5).contains(&(i % 9)) && (2..=4).contains(&(i / 9)))).then_some(usize::from(i % 9 > 4));
        let under = under_the_walls(&map, 1, class);
        assert!((0..map.len()).filter(|i| class(*i).is_some()).all(|i| under(i) == class(i)));
        assert_eq!([3, 4, 5].map(|x| under(3 * 9 + x)), [Some(0), None, Some(1)]);
        assert_eq!([3, 4, 5].map(|x| under(2 * 9 + x)), [Some(0), Some(0), Some(1)]);
        // of a map drawn with every third point the ones beside are three away
        let coarse = under_the_walls(&map, 3, |i| (i != 3 * 9 + 3).then_some(0));
        assert_eq!(coarse(3 * 9 + 3), Some(0));
    }

    #[test]
    fn a_letter_stands_in_the_middle_of_its_class() {
        let map = GroundMap { first: [0.0, 0.0], spacing: 1.0, count: [30, 11] };
        // the first ten columns are one class, the rest another but for one place that is marked
        let class = |i: usize| Some(usize::from(i % 30 >= 10));
        let m = middles(&map, 3, &class, &[5 * 30 + 20]);
        let (i, far) = m[0].unwrap();
        assert!([4, 5].contains(&(i % 30)) && far == 5, "{m:?}");
        assert!(m[1].is_some_and(|(i, _)| i != 5 * 30 + 20) && m[2].is_none(), "{m:?}");
    }

    #[test]
    fn the_page_has_the_map_the_figures_and_the_wind_in_both_languages() {
        for standard in WindStandard::ALL {
            for lang in [Lang::En, Lang::Nb] {
                let r = WindComfortReport { lang, ..study(standard) };
                let h = render(&r);
                assert!(h.contains("Block &lt;one&gt;") && h.contains("Test town &amp; sea") && h.contains(standard.label()), "{lang:?}");
                assert_eq!(h.matches("<svg").count(), h.matches("</svg>").count());
                assert_eq!(h.matches("<svg class=\"map\"").count(), 1 + 8);
                for c in standard.classes() {
                    assert!(h.contains(words(lang, c.good_for)), "{:?}", c.good_for);
                }
                assert!(h.contains(if lang == Lang::Nb { "225° (SV)" } else { "225° (SW)" }));
                // the shares of the ground add up
                let table = &h[h.find("var(--k0)\"></span><b>").unwrap()..];
                let whole: f64 = table[..table.find("var(--risk)").unwrap()].split(" %</td>").filter_map(|s| s.rsplit('>').next()?.parse::<f64>().ok()).sum();
                assert!((whole - 100.0).abs() < 0.3, "{whole}");
                assert!(!h.contains("NaN"));
            }
        }
    }

    #[test]
    fn every_class_and_danger_has_norwegian_words() {
        for s in WindStandard::ALL {
            for en in s.classes().iter().map(|c| c.good_for).chain(s.dangers().iter().map(|d| d.what)) {
                assert_ne!(words(Lang::Nb, en), en);
            }
        }
    }

    #[test]
    fn the_limits_read_as_the_standards_have_them() {
        let c = WindStandard::Nen8100.classes();
        assert_eq!(limit(Lang::En, c, 0), "above 5 m/s less than 2.5 % of the time");
        assert_eq!(limit(Lang::En, c, 4), "above 5 m/s 20 % of the time or more");
        assert_eq!(danger_limit(Lang::En, WindStandard::Nen8100.dangers(), 0), "above 15 m/s 0.05 to 0.3 % of the time");
        assert_eq!(danger_limit(Lang::Nb, WindStandard::LawsonLddc.dangers(), 0), "over 15 m/s 0.022 % av tiden eller mer");
        assert_eq!([0.0, 0.0137, 0.0002, 0.62, 12.34].map(small_share), ["0", "0.014", "0.001", "0.6", "12.3"]);
        assert_eq!([99.84, 99.984, 99.99999, 100.0].map(small_share), ["99.8", "99.984", "99.999", "100"]);
        assert_eq!((compass(Lang::En, 359.0), compass(Lang::Nb, 90.0), bearing(Lang::En, 22.5)), ("N", "Ø", "22.5° (NNE)".to_string()));
    }
}
