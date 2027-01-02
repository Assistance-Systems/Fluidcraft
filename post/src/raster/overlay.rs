// SPDX-License-Identifier: AGPL-3.0-or-later
//! What is drawn over the scene at the picture's final size: a colour bar for each scale,
//! stacked at the right; the axes triad in the scene's bottom-left corner; the title at the top;
//! the drawing's notes at the bottom left. [`layout`] also says where the scene itself goes: in
//! the space they leave, so nothing is drawn over the geometry but the triad. The title and the
//! notes take at most a quarter of the height each; lines beyond that are left out, and the last
//! line shown ends in "...".

use super::{blend_into, Image, RenderOptions, MAX_SIDE};
use crate::camera::{dot, Camera};
use crate::colormap;
use crate::font;
use crate::prim::{Drawing, Scale};
use fluidcraft_case::scene::BarOrientation;

/// Where everything goes in the picture.
pub(super) struct Layout {
    pub width: u32,
    pub height: u32,
    /// The scene's part of the picture: x0, y0, x1, y1 (ends exclusive), pixels.
    pub scene: [u32; 4],
    /// Pixels per point.
    pub ui: f32,
    /// Size of labels and notes, in whole multiples of the font.
    pub k: u32,
    pub title: Vec<String>,
    pub title_k: u32,
    pub bars: Vec<Bar>,
    pub notes: Vec<String>,
}

/// One colour bar.
pub(super) struct Bar {
    pub scale: usize,
    pub title: Vec<String>,
    /// Top of the title's first line.
    pub title_y: i32,
    /// The gradient: left, top, right, bottom (ends exclusive).
    pub rect: [i32; 4],
    /// Row of each tick, and its label unless that would overlap the one below.
    pub ticks: Vec<(i32, Option<String>)>,
    /// Left edge of the labels.
    pub label_x: i32,
}

/// Points → pixels, at least one.
fn px(points: f32, ui: f32) -> i32 {
    ((points * ui).round() as i32).max(1)
}

/// Text height of a line of labels or notes at size k, pixels.
fn line_height(k: u32) -> i32 {
    (font::LINE * k) as i32
}

/// Where along the bar `v` sits, 0 at the bottom (min) and 1 at the top (max).
fn fraction(s: &Scale, v: f64) -> f64 {
    if s.log && s.min > 0.0 && s.max > s.min && v > 0.0 {
        (v.ln() - s.min.ln()) / (s.max.ln() - s.min.ln())
    } else if s.max > s.min {
        (v - s.min) / (s.max - s.min)
    } else {
        0.5
    }
}

/// Ticks for a bar `bar_h` pixels tall: (value, label).
fn tick_labels(s: &Scale, bar_h: i32, k: u32) -> Vec<(f64, String)> {
    let fit = ((bar_h as f32 / (2.2 * line_height(k) as f32)) as usize).clamp(2, 10);
    let target = if s.labels > 0 { (s.labels as usize).clamp(2, 30) } else { fit };
    s.numbers(target)
}

/// A bar with a place of its own (an anchor, or a horizontal bar, which the column at the end of
/// the rows cannot hold): drawn over the scene, outside the column of the others.
fn is_placed(s: &Scale) -> bool {
    s.anchor.is_some() || s.orientation == Some(BarOrientation::Horizontal)
}

/// Where a placed bar sits: its gradient (left, top, right, bottom, ends exclusive), and the
/// rectangle with its title and numbers, which stays inside the picture. Its middle is the
/// scale's anchor, as fractions of the picture from its first pixel.
pub(super) struct Placed {
    pub vertical: bool,
    pub gradient: [i32; 4],
    pub all: [i32; 4],
    pub title: Vec<String>,
    /// Where the title's lines start across the picture.
    pub title_x: i32,
    /// Position along the bar (pixels from its start) of each tick and its label.
    pub ticks: Vec<(i32, String)>,
}

pub(super) fn placed(s: &Scale, lay: &Layout) -> Placed {
    let (pw, ph) = (lay.width as i32, lay.height as i32);
    let (k, ui) = (lay.k, lay.ui);
    let (m, line) = (px(10.0, ui), line_height(k));
    let vertical = s.orientation == Some(BarOrientation::Vertical);
    let [fx, fy] = s.anchor.unwrap_or(if vertical { [0.9, 0.5] } else { [0.5, 0.92] });
    let (cx, cy) = ((fx.clamp(0.0, 1.0) * pw as f32).round() as i32, (fy.clamp(0.0, 1.0) * ph as f32).round() as i32);
    let (thick, tick, gap) = (px(16.0, ui), px(5.0, ui), px(4.0, ui));
    let log = s.log && s.min > 0.0 && s.max > 0.0;
    let title = s.heading();
    if vertical {
        let bar_h = ((0.5 * ph as f32) as i32).clamp(4, (ph - 2 * m).max(4));
        let target = if s.labels > 0 { (s.labels as usize).clamp(2, 30) } else { ((bar_h as f32 / (2.2 * line as f32)) as usize).clamp(2, 10) };
        let labels = s.numbers(target);
        let label_w = labels.iter().map(|l| font::width(&l.1, k) as i32).max().unwrap_or(0);
        let total_w = thick + tick + gap + label_w;
        let lines = wrap(&title, (pw / 3).max(total_w), k);
        let title_w = widest(&lines, k);
        let head = lines.len() as i32 * line + gap;
        let x0 = (cx - thick / 2).clamp(m, (pw - total_w - m).max(m));
        let title_x = x0.clamp(m, (pw - title_w - m).max(m));
        let top = (cy - bar_h / 2).clamp(m + head, (ph - bar_h - m).max(m + head));
        let gradient = [x0, top, x0 + thick, top + bar_h];
        let span = (bar_h - 1).max(1) as f64;
        let ticks = labels.into_iter().map(|(v, l)| (((1.0 - fraction_of(s, v, log).clamp(0.0, 1.0)) * span).round() as i32, l)).collect();
        Placed { vertical, gradient, all: [x0.min(title_x), top - head, (x0 + total_w).max(title_x + title_w), top + bar_h], title: lines, title_x, ticks }
    } else {
        let bar_w = ((0.5 * pw as f32) as i32).clamp(4, (pw - 2 * m).max(4));
        let target = if s.labels > 0 { (s.labels as usize).clamp(2, 30) } else { ((bar_w as f32 / (9.0 * (font::ADVANCE * k) as f32)) as usize).clamp(2, 8) };
        let labels = s.numbers(target);
        let lines = wrap(&title, (pw - 2 * m).max(1), k);
        let title_w = widest(&lines, k);
        let head = lines.len() as i32 * line + gap;
        let span = (bar_w - 1).max(1) as f64;
        let ticks: Vec<(i32, String)> = labels.into_iter().map(|(v, l)| ((fraction_of(s, v, log).clamp(0.0, 1.0) * span).round() as i32, l)).collect();
        // the numbers are centred on their ticks and the title may be longer than the bar: how far
        // the numbers reach beyond the bar's ends keeps the bar in from the picture's edges
        let reach = |of: fn(i32, i32, i32) -> i32| ticks.iter().map(|(pos, l)| of(*pos, font::width(l, k) as i32, bar_w)).max().unwrap_or(0).max(0);
        let before = reach(|pos, w, _| w / 2 - pos);
        let after = reach(|pos, w, bar_w| pos - w / 2 + w - bar_w);
        let first = m.max(before);
        let x0 = (cx - bar_w / 2).clamp(first, (pw - bar_w - m.max(after)).max(first));
        let title_x = x0.clamp(m, (pw - title_w - m).max(m));
        let below = tick + gap + line;
        let top = (cy - thick / 2).clamp(m + head, (ph - thick - below - m).max(m + head));
        let gradient = [x0, top, x0 + bar_w, top + thick];
        let left = (x0 - m.max(before)).min(title_x);
        let right = (x0 + bar_w + m.max(after)).max(title_x + title_w);
        Placed { vertical, gradient, all: [left, top - head, right, top + thick + below], title: lines, title_x, ticks }
    }
}

fn fraction_of(s: &Scale, v: f64, log: bool) -> f64 {
    if log {
        (v.ln() - s.min.ln()) / (s.max.ln() - s.min.ln())
    } else {
        fraction(s, v)
    }
}

/// Break `s` into lines at most `max_w` pixels wide at text size k; words longer than a line are
/// cut.
fn wrap(s: &str, max_w: i32, k: u32) -> Vec<String> {
    let max_chars = (((max_w / k as i32) + 1) / font::ADVANCE as i32).max(1) as usize;
    let mut lines = Vec::new();
    for para in s.lines() {
        let mut cur = String::new();
        for word in para.split_whitespace() {
            let mut word: Vec<char> = word.chars().collect();
            while word.len() > max_chars {
                if !cur.is_empty() {
                    lines.push(std::mem::take(&mut cur));
                }
                lines.push(word[..max_chars].iter().collect());
                word.drain(..max_chars);
            }
            if word.is_empty() {
                continue;
            }
            let n = cur.chars().count();
            if n > 0 && n + 1 + word.len() > max_chars {
                lines.push(std::mem::take(&mut cur));
            }
            if !cur.is_empty() {
                cur.push(' ');
            }
            cur.extend(word);
        }
        if !cur.is_empty() {
            lines.push(cur);
        }
    }
    lines
}

fn widest(lines: &[String], k: u32) -> i32 {
    lines.iter().map(|l| font::width(l, k) as i32).max().unwrap_or(0)
}

/// Height of a strip holding `n` lines of text at size k, with half the margin `m` above and
/// below them.
fn strip_height(n: usize, k: u32, m: i32) -> i32 {
    match n {
        0 => 0,
        n => (n as i32 - 1) * line_height(k) + (font::HEIGHT * k) as i32 + m,
    }
}

/// The first of `lines` that fit in a strip at most `room` pixels high at text size k. When some
/// are left out, the last one kept ends in "..." (shortened to stay within `max_w`), so the
/// picture shows that there was more.
fn keep_fitting(mut lines: Vec<String>, room: i32, m: i32, max_w: i32, k: u32) -> Vec<String> {
    let mut n = lines.len();
    while n > 0 && strip_height(n, k, m) > room {
        n -= 1;
    }
    if n < lines.len() {
        lines.truncate(n);
        if let Some(last) = lines.last_mut() {
            while !last.is_empty() && font::width(&format!("{}...", last.trim_end()), k) as i32 > max_w {
                last.pop();
            }
            last.truncate(last.trim_end().len());
            last.push_str("...");
        }
    }
    lines
}

/// Lay out the picture: colour-bar column at the right, title strip at the top, notes strip at
/// the bottom, the scene in what is left.
pub(super) fn layout(d: &Drawing, opts: &RenderOptions) -> Layout {
    let (w, h) = (opts.width.clamp(1, MAX_SIDE), opts.height.clamp(1, MAX_SIDE));
    let (wi, hi) = (w as i32, h as i32);
    let ui = if opts.scale_factor.is_finite() && opts.scale_factor > 0.0 { opts.scale_factor.clamp(0.25, 16.0) } else { 1.0 };
    let k = ((2.0 * ui).round() as u32).max(1);
    let line = line_height(k);
    let m = px(10.0, ui);

    // colour bars, stacked in a column at the right
    let mut bars = Vec::new();
    let mut column = 0;
    let shown: Vec<usize> = (0..d.scales.len()).filter(|i| !d.scales[*i].hidden && !is_placed(&d.scales[*i])).collect();
    if opts.colour_bars && !shown.is_empty() {
        let n = shown.len() as i32;
        let (bw, tick, gap) = (px(16.0, ui), px(5.0, ui), px(4.0, ui));
        let between = line;
        let avail = hi - 2 * m;
        let slot = (avail - (n - 1) * between) / n;
        let max_bar = (0.6 * hi as f32) as i32;
        let cap = wi / 4;
        let mut sized = Vec::new();
        for s in shown.iter().map(|i| &d.scales[*i]) {
            let title = s.heading();
            // size the bar as if the title took one line, to find how wide the labels are; then
            // wrap the title to that width and size again
            let first = (slot - 3 * line).min(max_bar).max(4);
            let content = bw + tick + gap + tick_labels(s, first, k).iter().map(|(_, l)| font::width(l, k) as i32).max().unwrap_or(0);
            let title_w = content.max((font::width(&title, k) as i32).min(cap));
            let title = wrap(&title, title_w, k);
            let bar_h = (slot - title.len() as i32 * line - 2 * line).min(max_bar).max(4);
            let labels = tick_labels(s, bar_h, k);
            let content = content.max(bw + tick + gap + labels.iter().map(|(_, l)| font::width(l, k) as i32).max().unwrap_or(0));
            column = column.max(content.max(widest(&title, k)) + 2 * m);
            sized.push((title, bar_h, labels));
        }
        column = column.min(wi * 9 / 20);
        let x0 = wi - column + m;
        let total: i32 = sized.iter().map(|(t, b, _)| t.len() as i32 * line + b + 2 * line).sum::<i32>() + (n - 1) * between;
        let mut y = m + ((avail - total) / 2).max(0);
        for (j, (title, bar_h, labels)) in sized.into_iter().enumerate() {
            let i = shown[j];
            let s = &d.scales[i];
            let title_y = y;
            let top = y + title.len() as i32 * line + line;
            let bottom = top + bar_h;
            let span = (bar_h - 1).max(1) as f64;
            let mut last_label: Option<i32> = None;
            let ticks = labels
                .into_iter()
                .map(|(v, l)| {
                    let row = bottom - 1 - (fraction(s, v).clamp(0.0, 1.0) * span).round() as i32;
                    // labels go up the bar; one too close to the last shown is left out
                    let show = last_label.is_none_or(|r| r - row >= line - k as i32);
                    if show {
                        last_label = Some(row);
                    }
                    (row, show.then_some(l))
                })
                .collect();
            bars.push(Bar { scale: i, title, title_y, rect: [x0, top, x0 + bw, bottom], ticks, label_x: x0 + bw + tick + gap });
            y = bottom + line + between;
        }
    }
    let scene_w = (wi - column).max(1);

    // title strip at the top, notes strip at the bottom
    let title_k = k + (k / 2).max(1);
    // (each at most a quarter of the height; lines that do not fit are left out)
    let title = opts.title.as_deref().map(|t| wrap(t, scene_w - 2 * m, title_k)).unwrap_or_default();
    let title = keep_fitting(title, hi / 4, m, scene_w - 2 * m, title_k);
    let title_h = strip_height(title.len(), title_k, m);
    let notes: Vec<String> = d.notes.iter().flat_map(|n| wrap(n, scene_w - 2 * m, k)).collect();
    let notes = keep_fitting(notes, hi / 4, m, scene_w - 2 * m, k);
    let notes_h = strip_height(notes.len(), k, m);
    let y1 = (hi - notes_h).max(title_h + 1);
    Layout { width: w, height: h, scene: [0, title_h as u32, scene_w as u32, y1 as u32], ui, k, title, title_k, bars, notes }
}

/// Dark text on a light (or see-through) background, light text on a dark one; and a softer
/// shade of it for notes.
fn ink(background: [u8; 4]) -> ([u8; 4], [u8; 4]) {
    let lum = 0.2126 * background[0] as f32 + 0.7152 * background[1] as f32 + 0.0722 * background[2] as f32;
    if background[3] < 128 || lum > 128.0 {
        ([25, 25, 25, 255], [90, 90, 90, 255])
    } else {
        ([235, 235, 235, 255], [175, 175, 175, 255])
    }
}

/// Draw the overlays onto the finished scene.
pub(super) fn draw(img: &mut Image, d: &Drawing, cam: &Camera, opts: &RenderOptions, lay: &Layout) {
    let (fg, soft) = ink(opts.background);
    let (k, ui) = (lay.k, lay.ui);
    let line = line_height(k);
    let m = px(10.0, ui);
    let [sx0, sy0, sx1, sy1] = lay.scene.map(|v| v as i32);

    // where line `i` of the title starts
    let title_at = |i: usize, l: &str| {
        let x = sx0 + ((sx1 - sx0) - font::width(l, lay.title_k) as i32) / 2;
        (x.max(m), m / 2 + i as i32 * line_height(lay.title_k))
    };
    for (i, l) in lay.title.iter().enumerate() {
        let (x, y) = title_at(i, l);
        text(img, x, y, l, lay.title_k, fg);
    }

    for bar in &lay.bars {
        let s = &d.scales[bar.scale];
        for (i, l) in bar.title.iter().enumerate() {
            text(img, bar.rect[0], bar.title_y + i as i32 * line, l, k, fg);
        }
        let [x0, top, x1, bottom] = bar.rect;
        let span = (bottom - 1 - top).max(1) as f32;
        for y in top..bottom {
            let fr = (bottom - 1 - y) as f32 / span;
            let t = if s.max > s.min { fr } else { 0.5 };
            let t = if s.reversed { 1.0 - t } else { t };
            let c = colormap::rgb(&s.map, colormap::banded(t, s.levels));
            fill(img, x0, y, x1 - x0, 1, [c[0], c[1], c[2], 255]);
        }
        let t = px(1.0, ui);
        // frame
        fill(img, x0 - t, top - t, x1 - x0 + 2 * t, t, fg);
        fill(img, x0 - t, bottom, x1 - x0 + 2 * t, t, fg);
        fill(img, x0 - t, top, t, bottom - top, fg);
        fill(img, x1, top, t, bottom - top, fg);
        let tick_len = bar.label_x - x1 - px(4.0, ui);
        for (row, label) in &bar.ticks {
            fill(img, x1, row - t / 2, tick_len, t, fg);
            if let Some(l) = label {
                text(img, bar.label_x, row - (font::ASCENT * k) as i32 / 2, l, k, fg);
            }
        }
    }

    if opts.axes {
        let len = px(34.0, ui) as f32;
        let room = len + (font::ADVANCE * k) as f32 * 1.5;
        let o = [sx0 as f32 + m as f32 + room, sy1 as f32 - m as f32 - room];
        let (right, up, back) = cam.basis();
        let mut axes = [([1.0, 0.0, 0.0], [215, 40, 40, 255], "X"), ([0.0, 1.0, 0.0], [30, 150, 30, 255], "Y"), ([0.0, 0.0, 1.0], [40, 80, 220, 255], "Z")];
        // the axis pointing most away from the viewer first
        axes.sort_by(|a, b| dot(a.0, back).total_cmp(&dot(b.0, back)));
        let screen = |e: [f32; 3]| [dot(e, right), -dot(e, up)];
        let all = axes.iter().fold([0.0, 0.0], |s, a| [s[0] + screen(a.0)[0], s[1] + screen(a.0)[1]]);
        let gap = (font::ADVANCE * k) as f32;
        for (e, colour, name) in axes {
            let dir = screen(e);
            let l = dir[0].hypot(dir[1]);
            line_aa(img, o, [o[0] + len * dir[0], o[1] + len * dir[1]], px(1.2, ui) as f32 * 0.5 + 0.5, colour);
            // the letter just beyond the tip; for an axis seen end-on, on the side away from the
            // other two
            let c = if l > 0.3 {
                [o[0] + len * dir[0] + gap * dir[0] / l, o[1] + len * dir[1] + gap * dir[1] / l]
            } else {
                let away = [dir[0] - all[0], dir[1] - all[1]];
                let n = away[0].hypot(away[1]);
                let away = if n > 1e-3 { [away[0] / n, away[1] / n] } else { [0.7, 0.7] };
                [o[0] + 1.2 * gap * away[0], o[1] + 1.2 * gap * away[1]]
            };
            text(img, (c[0] - (font::WIDTH * k) as f32 / 2.0).round() as i32, (c[1] - (font::ASCENT * k) as f32 / 2.0).round() as i32, name, k, colour);
        }
    }

    for (i, l) in lay.notes.iter().enumerate() {
        text(img, m, sy1 + m / 2 + i as i32 * line, l, k, soft);
    }

    // colour bars with a place of their own, over the scene
    if opts.colour_bars {
        for s in d.scales.iter().filter(|s| !s.hidden && is_placed(s)) {
            draw_placed(img, s, opts, lay, fg);
        }
    }

    // the scene's own text, placed by fractions of the picture from its first pixel, centred on
    // its point; a little smaller or in two lines when it would not fit across the picture, or
    // beside the colour bars at its end (which only a line that is placed there lies over), on a
    // soft panel of the background's colour so it reads over any field. A line that would lie
    // over the title goes below its strip, and the next one below that when it is in its way.
    // Placeholders are filled in from the drawing's live values.
    let (pw, ph) = (lay.width as i32, lay.height as i32);
    let mut taken: Vec<[i32; 4]> = lay
        .title
        .iter()
        .enumerate()
        .map(|(i, l)| {
            let (x, y) = title_at(i, l);
            [x, y, x + font::width(l, lay.title_k) as i32, sy0]
        })
        .collect();
    let mut texts: Vec<&fluidcraft_case::scene::Annotation> = d.annotations.iter().collect();
    texts.sort_by(|a, b| a.y.total_cmp(&b.y));
    for a in texts {
        let words = crate::live::expand(&a.text, d.live.as_ref());
        let at = (a.x.clamp(0.0, 1.0) * pw as f32).round() as i32;
        let end = if at < sx1 { sx1 } else { pw };
        let (ka, lines) = fitted(&words, end - 2 * m, ((a.size / 6.0 * ui).round() as u32).clamp(1, 12));
        if lines.is_empty() {
            continue;
        }
        let wide = |l: &str| font::width(l, ka) as i32;
        let (w, h, pad) = (lines.iter().map(|l| wide(l)).max().unwrap_or(0), lines.len() as i32 * line_height(ka), 2 * ka as i32);
        let y = (a.y.clamp(0.0, 1.0) * ph as f32).round() as i32 - h / 2;
        let (x, said) = ((at - w / 2).clamp(0, (end - w).max(0)), y.clamp(0, (ph - h).max(0)));
        let mut y = said;
        while let Some(t) = taken.iter().find(|t| x - pad < t[2] && x + w + pad > t[0] && y - pad < t[3] && y + h > t[1]) {
            y = t[3] + pad;
        }
        // (in a picture too small for both it stays where it says)
        if y != said && y + h <= ph {
            taken.push([x - pad, y - pad, x + w + pad, y + h]);
        } else {
            y = said;
        }
        let bg = opts.background;
        if bg[3] > 0 {
            fill(img, x - pad, y - pad, w + 2 * pad, h + pad, [bg[0], bg[1], bg[2], 200]);
        }
        for (i, l) in lines.iter().enumerate() {
            text(img, x + (w - wide(l)) / 2, y + i as i32 * line_height(ka), l, ka, fg);
        }
    }
}

/// One bar with a place of its own: the gradient (smallest value at the start of a horizontal bar and
/// the end of a vertical one's height), its frame, ticks and numbers, and its title above, on a soft
/// panel of the background's colour.
fn draw_placed(img: &mut Image, s: &Scale, opts: &RenderOptions, lay: &Layout, fg: [u8; 4]) {
    let p = placed(s, lay);
    let (k, ui) = (lay.k, lay.ui);
    let (line, t, gap) = (line_height(k), px(1.0, ui), px(4.0, ui));
    let [ax0, ay0, ax1, ay1] = p.all;
    let bg = opts.background;
    if bg[3] > 0 {
        fill(img, ax0 - gap, ay0 - gap, ax1 - ax0 + 2 * gap, ay1 - ay0 + 2 * gap, [bg[0], bg[1], bg[2], 200]);
    }
    let [x0, top, x1, bottom] = p.gradient;
    for (i, l) in p.title.iter().enumerate() {
        text(img, p.title_x, top - gap - (p.title.len() - i) as i32 * line, l, k, fg);
    }
    let colour = |f: f32| {
        let t = if s.max > s.min { f } else { 0.5 };
        let t = if s.reversed { 1.0 - t } else { t };
        let c = colormap::rgb(&s.map, colormap::banded(t, s.levels));
        [c[0], c[1], c[2], 255]
    };
    if p.vertical {
        let span = (bottom - 1 - top).max(1) as f32;
        for y in top..bottom {
            fill(img, x0, y, x1 - x0, 1, colour((bottom - 1 - y) as f32 / span));
        }
    } else {
        let span = (x1 - 1 - x0).max(1) as f32;
        for x in x0..x1 {
            fill(img, x, top, 1, bottom - top, colour((x - x0) as f32 / span));
        }
    }
    fill(img, x0 - t, top - t, x1 - x0 + 2 * t, t, fg);
    fill(img, x0 - t, bottom, x1 - x0 + 2 * t, t, fg);
    fill(img, x0 - t, top, t, bottom - top, fg);
    fill(img, x1, top, t, bottom - top, fg);
    let tick_len = px(5.0, ui);
    let mut last = i32::MIN / 2;
    for (pos, label) in &p.ticks {
        if p.vertical {
            let y = top + pos;
            fill(img, x1, y - t / 2, tick_len, t, fg);
            if last - y >= line - k as i32 || last < 0 {
                text(img, x1 + tick_len + gap, y - (font::ASCENT * k) as i32 / 2, label, k, fg);
                last = y;
            }
        } else {
            let x = x0 + pos;
            fill(img, x - t / 2, bottom, t, tick_len, fg);
            let w = font::width(label, k) as i32;
            if x - w / 2 > last + gap || last < 0 {
                text(img, x - w / 2, bottom + tick_len + gap, label, k, fg);
                last = x + w / 2;
            }
        }
    }
}

/// Blend `c` over pixel (x, y) with `cover` (0..1) of its opacity; outside the picture, nothing.
fn put(img: &mut Image, x: i32, y: i32, c: [u8; 4], cover: f32) {
    if x < 0 || y < 0 || x >= img.width as i32 || y >= img.height as i32 {
        return;
    }
    let i = (y as usize * img.width as usize + x as usize) * 4;
    let mut p = [img.rgba[i], img.rgba[i + 1], img.rgba[i + 2], img.rgba[i + 3]];
    let a = cover * c[3] as f32 / 255.0;
    if a >= 1.0 {
        p = c;
    } else if a > 0.0 {
        blend_into(&mut p, [c[0] as f32, c[1] as f32, c[2] as f32], a);
    }
    img.rgba[i..i + 4].copy_from_slice(&p);
}

/// A rectangle `w` × `h` with its top-left at (x, y).
fn fill(img: &mut Image, x: i32, y: i32, w: i32, h: i32, c: [u8; 4]) {
    for yy in y.max(0)..(y + h).min(img.height as i32) {
        for xx in x.max(0)..(x + w).min(img.width as i32) {
            put(img, xx, yy, c, 1.0);
        }
    }
}

/// One line of text at k times the font's size, the top of its capitals at y.
fn text(img: &mut Image, x: i32, y: i32, s: &str, k: u32, c: [u8; 4]) {
    let k = k as i32;
    for (cx, cy) in font::dots(s) {
        fill(img, x + cx as i32 * k, y + cy as i32 * k, k, k, c);
    }
}

/// A line with round ends and a soft edge, `half_width` either side of a → b.
fn line_aa(img: &mut Image, a: [f32; 2], b: [f32; 2], half_width: f32, c: [u8; 4]) {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len2 = d[0] * d[0] + d[1] * d[1];
    let r = half_width + 1.0;
    let (x0, x1) = ((a[0].min(b[0]) - r).floor() as i32, (a[0].max(b[0]) + r).ceil() as i32);
    let (y0, y1) = ((a[1].min(b[1]) - r).floor() as i32, (a[1].max(b[1]) + r).ceil() as i32);
    for y in y0..y1 {
        for x in x0..x1 {
            let p = [x as f32 + 0.5 - a[0], y as f32 + 0.5 - a[1]];
            let f = if len2 > 0.0 { ((p[0] * d[0] + p[1] * d[1]) / len2).clamp(0.0, 1.0) } else { 0.0 };
            let e = [p[0] - f * d[0], p[1] - f * d[1]];
            let cover = (half_width + 0.5 - (e[0] * e[0] + e[1] * e[1]).sqrt()).min(1.0);
            if cover > 0.0 {
                put(img, x, y, c, cover);
            }
        }
    }
}

/// The text of a note in a room `room` pixels wide, its letters `picked` times the font's size:
/// each of its lines as it is, up to a third smaller where that makes it fit, else broken into
/// two of about the same length. Only a text that takes more than that gets smaller still.
fn fitted(words: &str, room: i32, picked: u32) -> (u32, Vec<String>) {
    let widest = |parts: &mut dyn Iterator<Item = &str>, k: u32| parts.map(|p| font::width(p, k) as i32).max().unwrap_or(0);
    let count = words.lines().count();
    let whole = (1..=picked).rev().find(|&k| widest(&mut words.lines(), k) <= room);
    if let Some(k) = whole.filter(|k| 3 * k >= 2 * picked) {
        return (k, words.lines().map(String::from).collect());
    }
    let k = (1..=picked).rev().find(|&k| widest(&mut words.split_whitespace(), k) <= room && wrap(words, room, k).len() <= 2 * count).unwrap_or(1);
    let lines = wrap(words, room, k);
    // as narrow as the same number of lines goes, with no word cut
    let even = (widest(&mut words.split_whitespace(), k)..room).rev().map(|w| wrap(words, w, k)).take_while(|l| l.len() == lines.len()).last();
    (k, even.unwrap_or(lines))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_note_is_broken_in_two_before_it_gets_too_small_to_read() {
        let line = "10 W from the chip: through the paste into the heat sink, and into the air";
        let room = |k: u32| font::width(line, k) as i32;
        // at its size, or a little smaller, on one line
        assert_eq!(fitted(line, room(3), 3), (3, vec![line.to_string()]));
        assert_eq!(fitted(line, room(2), 3), (2, vec![line.to_string()]));
        // it took the smallest letters there are here: now it keeps its size, on two lines of about the same length
        let (k, two) = fitted(line, room(2) - 1, 3);
        assert_eq!((k, two.iter().map(String::as_str).collect::<Vec<_>>()), (3, vec!["10 W from the chip: through the paste", "into the heat sink, and into the air"]));
        // a small picture has smaller letters, still on two lines
        assert_eq!(fitted(line, room(1) * 2 / 3, 3), (1, two.clone()));
        assert!(fitted(line, 100, 3).1.iter().all(|l| font::width(l, 1) <= 100));
        // lines that a text has of its own stay
        assert_eq!(fitted("Wake\nof the mirror", 400, 3), (3, vec!["Wake".to_string(), "of the mirror".to_string()]));
        assert_eq!(fitted("", 400, 3), (3, vec![]));
    }

    #[test]
    fn wrapping_keeps_lines_inside_the_width() {
        let k = 2;
        let w = font::width("abcdefghij", k) as i32;
        let lines = wrap("Velocity magnitude in the wake (m/s)", w, k);
        assert!(lines.len() > 1 && lines.iter().all(|l| font::width(l, k) as i32 <= w), "{lines:?}");
        assert_eq!(lines.join(" "), "Velocity magnitude in the wake (m/s)");
        // a word longer than a line is cut
        assert_eq!(wrap("abcdefghijklmnop", w, k), vec!["abcdefghij", "klmnop"]);
        assert!(wrap("", w, k).is_empty());
    }

    #[test]
    fn the_scene_gets_what_the_overlays_leave() {
        let scale = Scale {
            title: "Pressure".into(),
            unit: "Pa".into(),
            map: Default::default(),
            min: -1.0,
            max: 1.0,
            levels: 0,
            log: false,
            reversed: false,
            labels: 0,
            hidden: false,
            ..Default::default()
        };
        let mut d = Drawing { scales: vec![scale.clone()], ..Drawing::default() };
        let opts = RenderOptions { width: 1280, height: 720, ..RenderOptions::default() };
        let l = layout(&d, &opts);
        assert!(l.scene[2] < 1280 && l.scene[2] > 900 && l.scene[1] == 0 && l.scene[3] == 720, "{:?}", l.scene);
        let bar = &l.bars[0];
        assert!(bar.rect[0] >= l.scene[2] as i32 && bar.rect[3] - bar.rect[1] > 300);
        assert!(bar.ticks.iter().filter(|t| t.1.is_some()).count() >= 3);
        // ticks run up the bar from the minimum
        assert!(bar.ticks.windows(2).all(|w| w[1].0 < w[0].0));
        // a title and notes take strips at the top and bottom; no bars, the whole width
        d.notes = vec!["no field \"Q-criterion\" in this solution".into()];
        let l = layout(&d, &RenderOptions { title: Some("Wake".into()), colour_bars: false, ..opts.clone() });
        assert!(l.scene[1] > 0 && l.scene[3] < 720 && l.scene[2] == 1280 && l.bars.is_empty());
        // two scales stack
        d.scales.push(Scale { title: "Velocity: x".into(), unit: "m/s".into(), ..scale });
        let l = layout(&d, &opts);
        assert_eq!(l.bars.len(), 2);
        assert!(l.bars[1].title_y > l.bars[0].rect[3]);
        // a hidden scale draws no bar; the other keeps its own scale index
        d.scales[0].hidden = true;
        let l = layout(&d, &opts);
        assert_eq!((l.bars.len(), l.bars[0].scale), (1, 1));
        // asked-for number count: about that many ticks
        d.scales[1].labels = 3;
        let l = layout(&d, &opts);
        let n = l.bars[0].ticks.len();
        assert!((2..=5).contains(&n), "{n}");
    }

    #[test]
    fn a_horizontal_bars_panel_holds_its_title_and_end_numbers() {
        let (width, height) = (400, 300);
        for anchor in [0.05, 0.5, 0.95] {
            let s = Scale {
                title: "Velocity magnitude in the wake of the body".into(),
                unit: "m/s".into(),
                min: -123456.0,
                max: 123456.0,
                anchor: Some([anchor, 0.9]),
                orientation: Some(BarOrientation::Horizontal),
                ..Default::default()
            };
            let d = Drawing { scales: vec![s.clone()], ..Drawing::default() };
            let lay = layout(&d, &RenderOptions { width, height, ..RenderOptions::default() });
            let p = placed(&s, &lay);
            let [x0, _, x1, _] = p.all;
            let holds = |left: i32, text: &str| {
                let right = left + font::width(text, lay.k) as i32;
                assert!(left >= x0 && right <= x1, "anchor {anchor}: \"{text}\" at {left}..{right}, panel {x0}..{x1}");
                assert!(left >= 0 && right <= width as i32, "anchor {anchor}: \"{text}\" at {left}..{right}, picture {width}");
            };
            assert!(!p.title.is_empty() && p.ticks.len() >= 2);
            for line in &p.title {
                holds(p.title_x, line);
            }
            for (pos, label) in &p.ticks {
                holds(p.gradient[0] + pos - font::width(label, lay.k) as i32 / 2, label);
            }
        }
    }

    #[test]
    fn text_that_does_not_fit_its_strip_is_cut_with_dots() {
        let d = Drawing { notes: (1..=20).map(|i| format!("note number {i}")).collect(), ..Drawing::default() };
        let opts = RenderOptions { width: 400, height: 200, title: Some("a long title ".repeat(20)), ..RenderOptions::default() };
        let l = layout(&d, &opts);
        let m = px(10.0, l.ui);
        // each strip keeps whole lines and takes at most a quarter of the height
        assert!(!l.notes.is_empty() && l.notes.len() < 20, "{:?}", l.notes);
        assert!(strip_height(l.notes.len(), l.k, m) <= 50 && strip_height(l.title.len(), l.title_k, m) <= 50);
        assert!(l.notes.last().unwrap().ends_with("...") && l.title.last().unwrap().ends_with("..."), "{:?} {:?}", l.title, l.notes);
        assert!(l.notes.iter().all(|n| font::width(n, l.k) as i32 <= 400 - 2 * m));
        assert!(l.title.iter().all(|t| font::width(t, l.title_k) as i32 <= 400 - 2 * m));
        assert_eq!(l.scene[1] as i32, strip_height(l.title.len(), l.title_k, m));
        assert_eq!(l.scene[3] as i32, 200 - strip_height(l.notes.len(), l.k, m));
        // what fits is left alone
        let d = Drawing { notes: vec!["one note".into(), "and another".into()], ..Drawing::default() };
        assert_eq!(layout(&d, &RenderOptions::default()).notes, vec!["one note", "and another"]);
    }
}
