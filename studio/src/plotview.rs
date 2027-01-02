// SPDX-License-Identifier: AGPL-3.0-or-later
//! A plot tab: a plot of the case (fluidcraft_api::plots) drawn with egui_plot in its style, the
//! same ranges, axes and lines as the pictures fluidcraft_report::plot draws for agents and the
//! HTML report; its data table; and the Axes and Series sections of a plot's panel, which edit a
//! copy of its style that the caller sets with object.set.

use eframe::egui;
use egui::{Color32, RichText};
use egui_plot::{log_grid_spacer, AxisHints, Corner, GridInput, GridMark, HLine, HPlacement, Legend, Line, LineStyle, PlotBounds, PlotPoints, Points};
use fluidcraft_case::plotstyle::{colour_hex, Axis, AxisStyle, NumberFormat, PlotStyle, SeriesStyle};
use fluidcraft_report::model::Plot;
use fluidcraft_report::plot::{axis_label, drawn, ranges, thin, tick_label, ticks, ticks_along};
use std::ops::RangeInclusive;

/// Plot coordinates of a value on an axis: its logarithm on a log axis (None at or below zero).
fn coord(a: &AxisStyle, v: f64) -> Option<f64> {
    if !v.is_finite() {
        None
    } else if a.log {
        (v > 0.0).then(|| v.log10())
    } else {
        Some(v)
    }
}

/// The value at plot coordinate `c` of an axis.
fn value(a: &AxisStyle, c: f64) -> f64 {
    if a.log {
        10f64.powf(c)
    } else {
        c
    }
}

/// What a plot shows, as drawn: the bounds in view (plot coordinates) and how the first axis's
/// coordinates read as values, to lock the range in view.
pub struct Shown {
    pub bounds: PlotBounds,
    /// The first axis's range FluidCraft put in view this frame (plot coordinates); none when
    /// the range is locked, or you took it over.
    y_set: Option<[f64; 2]>,
    /// You dragged or zoomed the plot: its first axis keeps your range (a double click gives it back).
    manual: bool,
}

/// What the plot's first axis was doing at the end of the last frame: the range put in view, and
/// whether you have taken it over by dragging or zooming.
#[derive(Clone, Copy, Default)]
struct YRange {
    set: Option<[f64; 2]>,
    manual: bool,
}

/// A plot with more curves than this names them in a list beside it: the legend in its corner
/// would cover the curves it names.
const LEGEND_BESIDE: usize = 4;
/// The width of that list, points.
const LEGEND_WIDTH: f32 = 210.0;
/// How far apart grid lines are, points, from those too close to draw to those drawn in the text's
/// own colour: lines as far apart as a plot has them stay faint beside its curves.
pub const GRID: egui::Rangef = egui::Rangef { min: 8.0, max: 2400.0 };
/// How far apart the numbers on an axis are at least, points: along the horizontal axis, where they
/// stand beside each other, and along the vertical one. egui writes them faint when they are nearer.
const BESIDE: f64 = 80.0;
const STACKED: f64 = 30.0;

/// An empty plot as all of Studio's are: with a faint grid, and numbers on its axes where the
/// report's plots have them.
pub fn empty<'a>(id: impl egui::AsIdSalt) -> egui_plot::Plot<'a> {
    let written = |m: GridMark, shown: &RangeInclusive<f64>| number(m, shown, &AxisStyle::default(), |v| v);
    egui_plot::Plot::new(id)
        .grid_spacing(GRID)
        .x_grid_spacer(|i| round_values(i, BESIDE, ""))
        .y_grid_spacer(|i| round_values(i, STACKED, ""))
        .x_axis_formatter(written)
        .y_axis_formatter(written)
}

/// The lines across an axis named `label`, each with its number, at round values that are `apart` points
/// from each other or more. (egui has them at whole powers of ten, or a tenth of one: an axis from 0.0091
/// to 0.0100 then has a single number.)
fn round_values(i: GridInput, apart: f64, label: &str) -> Vec<GridMark> {
    let (lo, hi) = i.bounds;
    // (the step egui recommends is as long as the least of `GRID`)
    let length = (hi - lo) / i.base_step_size * f64::from(GRID.min);
    let at = ticks_along(label, lo, hi, (length / apart) as usize);
    let step_size = at.windows(2).next().map_or(hi - lo, |w| w[1] - w[0]);
    at.into_iter().map(|value| GridMark { value, step_size }).collect()
}

/// The number of the line `m` across an axis that shows `shown`. `own` gives the value it stands
/// for at a place along the axis.
fn number(m: GridMark, shown: &RangeInclusive<f64>, a: &AxisStyle, own: impl Fn(f64) -> f64) -> String {
    let [v, next, from, to] = [m.value, m.value + m.step_size, *shown.start(), *shown.end()].map(own);
    tick_label(v, (next - v).abs(), from.abs().max(to.abs()), a)
}

/// The range of the second axis, which goes over `second`, widened so that it has round values
/// at the lines of the first, which goes over `first` with `n` steps or so. `flip`: they go in
/// opposite directions.
fn round_beside(first: (f64, f64), second: (f64, f64), n: usize, flip: bool) -> (f64, f64) {
    let ((c0, c1), (v0, v1)) = (first, second);
    let Some(step) = ticks(c0, c1, n).windows(2).next().map(|w| w[1] - w[0]) else { return second };
    let least = (v1 - v0) * step / (c1 - c0);
    if !(least > 0.0 && least.is_finite()) {
        return second;
    }
    // the second's value at `c` along the first is `slope * c`, and a whole number of its own steps
    let mag = 10f64.powf(least.log10().floor());
    for own in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0].map(|m| m * mag) {
        let slope = if flip { -own / step } else { own / step };
        let (lo, hi) = (slope * if flip { c1 } else { c0 }, slope * if flip { c0 } else { c1 });
        let steps = ((v1 - hi) / own - 1e-6).ceil();
        if steps <= (v0 - lo) / own + 1e-6 {
            return (lo + steps * own, hi + steps * own);
        }
    }
    second
}

/// Draw `plot` (and `before`, the simplified initialisation run's samples, dimmed) in its style,
/// with `marks` (name, value on the first axis) as dashed lines across it, such as a steady
/// run's residual limits. A sliding window or a locked range holds the view; otherwise it shows
/// the range the report draws (without the run's start-up transient) until you zoom or drag it
/// (a double click gives it back). A click on a name in the legend hides or shows its curve; a
/// plot with many curves has the legend in a list beside it, not over the curves. `in_a_page`: the
/// plot is in a page that scrolls, so the mouse wheel moves that and not the curves too.
pub fn draw(ui: &mut egui::Ui, id: &str, plot: &Plot, before: Option<&Plot>, marks: &[(String, f64)], in_a_page: bool) -> egui_plot::PlotResponse<Shown> {
    let d = drawn(plot);
    let listed: Vec<usize> = (0..plot.series.len()).filter(|&i| d[i].visible).collect();
    let beside = listed.len() > LEGEND_BESIDE;
    if !beside {
        return draw_curves(ui, id, plot, before, marks, in_a_page, false);
    }
    // the curves a click in the list hid are neither drawn nor in the range
    let key = egui::Id::unique(("plot legend hidden", id));
    let hidden: Vec<String> = ui.data(|m| m.get_temp(key)).unwrap_or_default();
    let named: Vec<(&str, Color32, bool)> = listed
        .iter()
        .map(|&i| {
            let c = d[i].rgb(ui.visuals().dark_mode);
            (plot.series[i].name.as_str(), Color32::from_rgb(c[0], c[1], c[2]), d[i].dashed)
        })
        .collect();
    let hidden = legend_beside(ui, id, &named, hidden);
    ui.data_mut(|m| m.insert_temp(key, hidden.clone()));
    if hidden.is_empty() {
        return draw_curves(ui, id, plot, before, marks, in_a_page, true);
    }
    let mut view = plot.clone();
    for name in hidden {
        view.style.series.entry(name).or_default().visible = false;
    }
    draw_curves(ui, id, &view, before, marks, in_a_page, true)
}

/// The curves of `draw`; `beside`: their names are listed beside the plot, so it has no legend.
fn draw_curves(ui: &mut egui::Ui, id: &str, plot: &Plot, before: Option<&Plot>, marks: &[(String, f64)], in_a_page: bool, beside: bool) -> egui_plot::PlotResponse<Shown> {
    let d = drawn(plot);
    let rg = ranges(plot);
    let sx = plot.style.x.clone();
    let (s1, s2) = (plot.style.y.clone(), plot.style.second());
    // with only second-axis series in view, the second axis is drawn as the only one
    let only_second = rg.first.is_none() && rg.second.is_some();
    let (a1, r1) = if only_second { (s2.clone(), rg.second.unwrap_or((0.0, 1.0))) } else { (s1.clone(), rg.first.unwrap_or((0.0, 1.0))) };
    // second-axis values onto first-axis coordinates: its range over the first's
    let map2 = match (rg.first, rg.second) {
        (Some(f), Some(s)) => {
            let (c0, c1) = (coord(&s1, f.0).unwrap_or(0.0), coord(&s1, f.1).unwrap_or(1.0));
            let (v0, v1) = (coord(&s2, s.0).unwrap_or(0.0), coord(&s2, s.1).unwrap_or(1.0));
            let flip = s2.reverse != s1.reverse;
            let own = if s1.log || s2.log || s2.locked() { (v0, v1) } else { round_beside((c0, c1), (v0, v1), (f64::from(ui.available_height()) / STACKED) as usize, flip) };
            Some((c0, c1, own.0, own.1, flip))
        }
        _ => None,
    };
    let to_first = move |c: f64| -> f64 {
        match map2 {
            Some((c0, c1, v0, v1, flip)) => {
                let f = if v1 > v0 { (c - v0) / (v1 - v0) } else { 0.5 };
                let f = if flip { 1.0 - f } else { f };
                c0 + f * (c1 - c0)
            }
            None => c,
        }
    };
    let from_first = move |y: f64| -> f64 {
        match map2 {
            Some((c0, c1, v0, v1, flip)) => {
                let f = if c1 > c0 { (y - c0) / (c1 - c0) } else { 0.5 };
                let f = if flip { 1.0 - f } else { f };
                v0 + f * (v1 - v0)
            }
            None => y,
        }
    };
    let label1 = axis_label(plot, Some(if only_second { Axis::Second } else { Axis::First }));
    let (fa1, fs2, fsx) = (a1.clone(), s2.clone(), sx.clone());
    let mut y_axes = vec![AxisHints::new_y().label(label1.clone()).formatter(move |m, shown| number(m, shown, &fa1, |c| value(&fa1, c)))];
    if map2.is_some() {
        y_axes.push(
            AxisHints::new_y()
                .label(axis_label(plot, Some(Axis::Second)))
                .placement(HPlacement::Right)
                .formatter(move |m, shown| number(m, shown, &fs2, |c| value(&fs2, from_first(c)))),
        );
    }
    let dark = ui.visuals().dark_mode;
    let palette = |i: usize, own: Option<[u8; 3]>| {
        let colours = if dark { fluidcraft_report::plot::PALETTE_DARK } else { fluidcraft_report::plot::PALETTE };
        let c = own.unwrap_or(colours[i % colours.len()]);
        Color32::from_rgb(c[0], c[1], c[2])
    };
    // the series as plot points, thinned to keep peaks, on their axis
    let series: Vec<(String, Vec<[f64; 2]>, usize)> = plot
        .series
        .iter()
        .enumerate()
        .filter(|(i, _)| d[*i].visible)
        .map(|(i, s)| {
            let (ax, second) = if d[i].axis == Axis::Second && !only_second { (&s2, true) } else { (&a1, false) };
            let pts: Vec<[f64; 2]> = thin(s, 1000)
                .into_iter()
                .filter_map(|(x, y)| {
                    let y = coord(ax, y)?;
                    Some([coord(&sx, x)?, if second { to_first(y) } else { y }])
                })
                .collect();
            (s.name.clone(), pts, i)
        })
        .collect();
    let pre: Vec<(String, Vec<[f64; 2]>, usize)> = before
        .map(|b| {
            b.series
                .iter()
                .enumerate()
                .filter(|(i, _)| d.get(*i).is_some_and(|d| d.visible))
                .map(|(i, s)| {
                    let (ax, second) = if d[i].axis == Axis::Second && !only_second { (&s2, true) } else { (&a1, false) };
                    let pts = thin(s, 1000).into_iter().filter_map(|(x, y)| Some([coord(&sx, x)?, if second { to_first(coord(ax, y)?) } else { coord(ax, y)? }])).collect();
                    (format!("{}, initialisation", s.name), pts, i)
                })
                .collect()
        })
        .unwrap_or_default();
    let hold_x = sx.window.is_some() || sx.locked();
    let hold_y = hold_x || a1.locked();
    let (x0, x1) = (coord(&sx, rg.x.0), coord(&sx, rg.x.1));
    let (y0, y1) = (coord(&a1, r1.0), coord(&a1, r1.1));
    let styled = d.clone();
    // the marks in first-axis coordinates
    let marks: Vec<(String, f64)> = marks.iter().filter_map(|(n, v)| Some((n.clone(), coord(&a1, *v)?))).collect();
    // the first axis's range: the one the report draws, without the run's start-up transient
    // (which would flatten the part that matters; the curve is clipped instead), until you drag or
    // zoom; a double click gives it back
    let y_key = egui::Id::unique(("plot y range", id));
    let y_state: YRange = ui.data(|d| d.get_temp(y_key)).unwrap_or_default();
    let mut plot_widget = empty(format!("monitor-{id}")).cursor_color(ui.visuals().weak_text_color()).allow_scroll(!in_a_page);
    let along = axis_label(plot, None);
    // (the coordinate along a logarithmic axis is a power of ten)
    plot_widget = if sx.log { plot_widget.x_grid_spacer(log_grid_spacer(10)) } else { plot_widget.x_grid_spacer(move |i| round_values(i, BESIDE, &along)) };
    if a1.log {
        plot_widget = plot_widget.y_grid_spacer(log_grid_spacer(10));
    }
    if !beside && !named_by_its_axis(&label1, &series, !pre.is_empty() || !marks.is_empty()) {
        // as large a share of the plot as its names need, beside the numbers of the axes
        let font = egui::TextStyle::Body.resolve(ui.style());
        let names = series.iter().chain(&pre).map(|(n, ..)| n).chain(marks.iter().map(|(n, _)| n));
        let sizes: Vec<egui::Vec2> = names.map(|n| ui.fonts_mut(|f| f.layout_no_wrap(n.clone(), font.clone(), Color32::PLACEHOLDER)).size()).collect();
        let room = (ui.available_size() - egui::vec2(70.0, 40.0)).max(egui::vec2(1.0, 1.0));
        let wide = sizes.iter().map(|s| s.x).fold(0.0, f32::max) + 40.0;
        let high = sizes.iter().map(|s| s.y + ui.spacing().item_spacing.y).sum::<f32>() + 16.0;
        let end = |r: (Option<f64>, Option<f64>), flip: bool| if flip { (r.1, r.0) } else { r };
        let on = |x: f64, y: f64| Some([share(end((x0, x1), sx.reverse), x)?, share(end((y0, y1), a1.reverse), y)?]);
        let mut curves: Vec<Vec<[f64; 2]>> = series.iter().chain(&pre).map(|(_, pts, _)| pts.iter().filter_map(|p| on(p[0], p[1])).collect()).collect();
        curves.extend(marks.iter().filter_map(|(_, y)| Some(vec![on(x0?, *y)?, on(x1?, *y)?])));
        let key = egui::Id::unique(("plot legend", id));
        let corner = legend_corner(&curves, [f64::from(wide / room.x), f64::from(high / room.y)], ui.data(|d| d.get_temp(key)));
        ui.data_mut(|d| d.insert_temp(key, corner));
        plot_widget = plot_widget.legend(Legend::default().position(corner));
    }
    let shown = plot_widget
        .x_axis_label(axis_label(plot, None))
        .x_axis_formatter(move |m, shown| number(m, shown, &fsx, |c| value(&fsx, c)))
        .custom_y_axes(y_axes)
        .invert_x(sx.reverse)
        .invert_y(a1.reverse)
        .show(ui, move |p| {
            for (name, pts, i) in pre {
                let c = palette(styled[i].palette, styled[i].colour).gamma_multiply(0.45);
                p.line(Line::new(name, PlotPoints::from(pts)).color(c).width(1.0).style(LineStyle::dashed_dense()));
            }
            for (name, pts, i) in series {
                let st = &styled[i];
                let c = palette(st.palette, st.colour);
                let mut line = Line::new(name.clone(), PlotPoints::from(pts.clone())).color(c).width(st.width as f32);
                if st.dashed {
                    line = line.style(LineStyle::dashed_loose());
                }
                p.line(line);
                if st.markers {
                    p.points(Points::new(name, PlotPoints::from(pts)).color(c).radius(2.5));
                }
            }
            for (name, y) in marks {
                p.hline(HLine::new(name, y).style(LineStyle::dashed_loose()));
            }
            if let (true, Some(x0), Some(x1)) = (hold_x, x0, x1) {
                p.set_plot_bounds_x(x0..=x1);
            }
            let (mut y_set, mut manual) = (None, y_state.manual && !hold_y);
            if let (Some(y0), Some(y1)) = (y0, y1) {
                let (lo, hi) = (y0.min(y1), y0.max(y1));
                if hold_y {
                    p.set_plot_bounds_y(lo..=hi);
                } else {
                    // the bounds in view are not the ones put there last frame: you dragged or zoomed
                    if let Some(last) = y_state.set {
                        let (now, tol) = (p.plot_bounds(), 1e-6 * (last[1] - last[0]).abs());
                        if (now.min()[1] - last[0]).abs() > tol || (now.max()[1] - last[1]).abs() > tol {
                            manual = true;
                        }
                    }
                    if p.response().double_clicked() {
                        manual = false;
                    }
                    if !manual {
                        p.set_plot_bounds_y(lo..=hi);
                        y_set = Some([lo, hi]);
                    }
                }
            }
            Shown { bounds: p.plot_bounds(), y_set, manual }
        });
    ui.data_mut(|d| d.insert_temp(y_key, YRange { set: shown.inner.y_set, manual: shown.inner.manual }));
    shown
}

/// How far `v` is from the first end of `r` to the other: 0 to 1.
fn share(r: (Option<f64>, Option<f64>), v: f64) -> Option<f64> {
    let (a, b) = (r.0?, r.1?);
    (a != b).then(|| (v - a) / (b - a))
}

/// The corner for a plot's legend: the usual one, unless curves go under it there and another corner has less of them.
/// `size` is the legend's, and the curves are in shares of the plot, from the corner where the axes begin. It stays
/// where it was (`before`) while nothing goes under it, so that it does not jump about while a run goes.
fn legend_corner(curves: &[Vec<[f64; 2]>], size: [f64; 2], before: Option<Corner>) -> Corner {
    // how much of the curves lies under a legend there
    let under = |c: Corner| -> f64 {
        let far = [matches!(c, Corner::RightTop | Corner::RightBottom), matches!(c, Corner::RightTop | Corner::LeftTop)];
        let hidden = |p: [f64; 2]| (0..2).all(|a| if far[a] { p[a] > 1.0 - size[a] } else { p[a] < size[a] });
        let mut length = 0.0;
        for w in curves.iter().flat_map(|c| c.windows(2)) {
            let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
            // (a curve of few points goes a long way between two of them)
            let steps = (0..2).map(|a| (4.0 * d[a].abs() / size[a]).ceil()).fold(1.0, f64::max).min(100.0);
            let there = (0..=steps as usize).filter(|k| hidden([0, 1].map(|a| w[0][a] + d[a] * *k as f64 / steps))).count();
            if there > 0 {
                length += d[0].hypot(d[1]) * there as f64 / (steps + 1.0);
            }
        }
        length
    };
    let now = before.unwrap_or(Corner::RightTop);
    let mut best = (now, under(now));
    for c in [Corner::RightTop, Corner::LeftTop, Corner::RightBottom, Corner::LeftBottom] {
        let length = under(c);
        if length < 0.5 * best.1 {
            best = (c, length);
        }
    }
    best.0
}

/// Whether the plot's axis names its one curve and nothing else in it needs a name (`more`: a
/// limit, the initialisation's curve): a legend would only lie over the end of the curve.
fn named_by_its_axis(label: &str, series: &[(String, Vec<[f64; 2]>, usize)], more: bool) -> bool {
    matches!(series, [(name, ..)] if !more && label.contains(name.as_str()))
}

/// The list beside a plot with many curves: a line in each curve's colour, dashed like the curve, and
/// its name, a click hides or shows it. `hidden`: the names hidden now; gives the names hidden after
/// this frame's clicks.
fn legend_beside(ui: &mut egui::Ui, id: &str, named: &[(&str, Color32, bool)], hidden: Vec<String>) -> Vec<String> {
    let mut now = hidden;
    egui::Panel::right(egui::Id::unique(("plot legend", id))).resizable(false).exact_size(LEGEND_WIDTH).frame(egui::Frame::new()).show_separator_line(false).show(ui, |ui| {
        egui::ScrollArea::vertical().id_salt(("plot legend scroll", id)).auto_shrink([false, false]).show(ui, |ui| {
            for &(name, colour, dashed) in named {
                let off = now.iter().any(|h| h == name);
                ui.horizontal(|ui| {
                    let (swatch, _) = ui.allocate_exact_size(egui::vec2(16.0, ui.text_style_height(&egui::TextStyle::Body)), egui::Sense::hover());
                    let (ends, line) = ([swatch.left_center(), swatch.right_center()], egui::Stroke::new(3.0, if off { colour.gamma_multiply(0.3) } else { colour }));
                    if dashed {
                        ui.painter().extend(egui::Shape::dashed_line(&ends, line, 6.0, 4.0));
                    } else {
                        ui.painter().line_segment(ends, line);
                    }
                    let text = if off { RichText::new(name).weak().strikethrough() } else { RichText::new(name) };
                    let tip = format!("{name}\nClick to {} this curve", if off { "show" } else { "hide" });
                    if ui.add(egui::Label::new(text).truncate().sense(egui::Sense::click())).on_hover_text(tip).clicked() {
                        if off {
                            now.retain(|h| h != name);
                        } else {
                            now.push(name.to_string());
                        }
                    }
                });
            }
        });
    });
    now
}

/// The range in view of `bounds` as values: horizontal and first axis, to lock them.
pub fn view_range(plot: &Plot, bounds: &PlotBounds) -> ((f64, f64), (f64, f64)) {
    let rg = ranges(plot);
    let only_second = rg.first.is_none() && rg.second.is_some();
    let a1 = if only_second { plot.style.second() } else { plot.style.y.clone() };
    let [x0, y0] = bounds.min();
    let [x1, y1] = bounds.max();
    ((value(&plot.style.x, x0), value(&plot.style.x, x1)), (value(&a1, y0), value(&a1, y1)))
}

/// A number for the data table: seven significant digits.
fn cell(v: f64) -> String {
    let a = v.abs();
    if v == 0.0 {
        "0".into()
    } else if (1e-3..1e7).contains(&a) {
        let decimals = (6 - a.log10().floor() as i32).max(0) as usize;
        format!("{v:.decimals$}")
    } else {
        format!("{v:.6e}")
    }
}

/// The plot's data as a table (STAR-CCM+: Tabulate): a column for the horizontal axis and one
/// per series, headed with their units. Only the rows in view are laid out, so a long run scrolls
/// smoothly.
pub fn data_table(ui: &mut egui::Ui, plot: &Plot) {
    let (head, rows) = fluidcraft_report::plot::data(plot);
    let row_h = ui.text_style_height(&egui::TextStyle::Monospace) + 4.0;
    let widths: Vec<f32> = head.iter().map(|h| (h.chars().count().max(13) as f32) * 7.5 + 10.0).collect();
    egui::ScrollArea::horizontal().id_salt("data table across").show(ui, |ui| {
        ui.vertical(|ui| {
            ui.horizontal(|ui| {
                for (h, w) in head.iter().zip(&widths) {
                    ui.add_sized([*w, row_h], egui::Label::new(RichText::new(h).strong()));
                }
            });
            ui.separator();
            egui::ScrollArea::vertical().id_salt("data table rows").auto_shrink([false, false]).show_rows(ui, row_h, rows.len(), |ui, range| {
                for r in &rows[range] {
                    ui.horizontal(|ui| {
                        for (v, w) in r.iter().zip(&widths) {
                            let text = v.map(cell).unwrap_or_default();
                            let l = ui.add_sized([*w, row_h], egui::Label::new(RichText::new(text).monospace()));
                            if let Some(v) = v {
                                l.on_hover_text(format!("{v}"));
                            }
                        }
                    });
                }
            });
        });
    });
}

/// A number box for an optional value: a tick to set it, the value when set.
fn optional(ui: &mut egui::Ui, text: &str, tip: &str, v: &mut Option<f64>, default: f64) {
    ui.horizontal(|ui| {
        let mut on = v.is_some();
        if ui.checkbox(&mut on, text).on_hover_text(tip).changed() {
            *v = on.then_some(default);
        }
        if let Some(x) = v {
            let speed = (x.abs() * 0.01).max(1e-6);
            ui.add(egui::DragValue::new(x).speed(speed).custom_formatter(|v, _| fluidcraft_api::report_table::number(v)));
        }
    });
}

/// One axis's rows of a plot's panel, on a copy of its style: title, log scale, reverse, locked
/// range, sliding window (the horizontal axis's, counted in `window_unit`) and number format.
/// `auto`: its automatic title; `data`: its range now.
pub fn axis_rows(ui: &mut egui::Ui, id: &str, a: &mut AxisStyle, auto: &str, data: (f64, f64), window_unit: Option<&str>) {
    ui.horizontal(|ui| {
        ui.label("Title");
        ui.add(egui::TextEdit::singleline(&mut a.label).hint_text(auto).desired_width(170.0)).on_hover_text("Empty: from the quantity and its unit");
    });
    ui.horizontal(|ui| {
        ui.checkbox(&mut a.log, "Log scale").on_hover_text("A logarithmic scale; values at or below zero are left out");
        ui.checkbox(&mut a.reverse, "Reverse").on_hover_text("Values grow the other way");
    });
    optional(ui, "Minimum", "Lock the lower end of the range (otherwise it follows the data)", &mut a.min, data.0);
    optional(ui, "Maximum", "Lock the upper end of the range (otherwise it follows the data)", &mut a.max, data.1);
    if let Some(unit) = window_unit {
        let default = if unit == "steps" { 1000.0 } else { ((data.1 - data.0) / 4.0).max(1e-6) };
        optional(ui, &format!("Sliding window, {unit}"), "Show only the last this much of the run, so the plot follows it", &mut a.window, default);
    }
    ui.horizontal(|ui| {
        ui.label("Numbers");
        let label = |f: &NumberFormat| match f {
            NumberFormat::Auto => "Automatic",
            NumberFormat::Fixed(_) => "Fixed decimals",
            NumberFormat::Scientific(_) => "Powers of ten",
        };
        egui::ComboBox::from_id_salt(format!("{id} number format")).selected_text(label(&a.format)).show_ui(ui, |ui| {
            for f in [NumberFormat::Auto, NumberFormat::Fixed(2), NumberFormat::Scientific(2)] {
                let same = std::mem::discriminant(&f) == std::mem::discriminant(&a.format);
                if ui.selectable_label(same, label(&f)).clicked() && !same {
                    a.format = f;
                }
            }
        });
        if let NumberFormat::Fixed(n) | NumberFormat::Scientific(n) = &mut a.format {
            ui.add(egui::DragValue::new(n).range(0..=8).suffix(" decimals"));
        }
    });
}

/// The Series rows of a plot's panel, on a copy of its style: for each series its axis, colour,
/// width, dashes, markers and whether it shows.
pub fn series_rows(ui: &mut egui::Ui, plot: &Plot, style: &mut PlotStyle, dark: bool) {
    // the automatic axis of each series follows the copy
    let d = drawn(&Plot { style: style.clone(), ..plot.clone() });
    for (s, dr) in plot.series.iter().zip(&d) {
        let mut st = style.series_style(&s.name);
        ui.horizontal(|ui| {
            ui.checkbox(&mut st.visible, RichText::new(&s.name).strong()).on_hover_text("Shown in the plot (a hidden series stays in its data)");
            if !s.unit.is_empty() {
                ui.weak(format!("[{}]", s.unit));
            }
        });
        ui.horizontal(|ui| {
            ui.add_space(18.0);
            let axis = |a: Option<Axis>| match a {
                None => format!("Automatic ({} axis)", if dr.axis == Axis::Second { "second" } else { "first" }),
                Some(Axis::First) => "First axis".into(),
                Some(Axis::Second) => "Second axis".into(),
            };
            egui::ComboBox::from_id_salt(format!("series axis {}", s.name))
                .selected_text(axis(st.axis))
                .show_ui(ui, |ui| {
                    for a in [None, Some(Axis::First), Some(Axis::Second)] {
                        if ui.selectable_label(st.axis == a, axis(a)).clicked() {
                            st.axis = a;
                        }
                    }
                })
                .response
                .on_hover_text("Automatic: the first axis, or the second for a unit other than the first series'");
            let mut rgb = dr.rgb(dark);
            let own = st.colour.is_some();
            if ui.color_edit_button_srgb(&mut rgb).on_hover_text(if own { "Its own colour" } else { "From the plot's colours; pick one to make it its own" }).changed() {
                st.colour = Some(colour_hex(rgb));
            }
            if own && ui.small_button("Automatic").on_hover_text("Back to the plot's colours").clicked() {
                st.colour = None;
            }
        });
        ui.horizontal(|ui| {
            ui.add_space(18.0);
            let mut w = st.width.unwrap_or(fluidcraft_report::plot::LINE_WIDTH);
            if ui.add(egui::DragValue::new(&mut w).range(0.5..=10.0).speed(0.05).suffix(" px")).on_hover_text("Line width").changed() {
                st.width = Some(w);
            }
            ui.checkbox(&mut st.dashed, "Dashed");
            ui.checkbox(&mut st.markers, "Markers").on_hover_text("A dot at every sample");
        });
        if st == SeriesStyle::default() {
            style.series.remove(&s.name);
        } else {
            style.series.insert(s.name.clone(), st);
        }
    }
}

/// Whether the user is in the middle of an edit: a field has the keyboard, or a button of the
/// mouse is down (dragging a value or a colour). A copy of a style is set when they are not.
pub fn editing(ctx: &egui::Context) -> bool {
    ctx.memory(|m| m.focused().is_some()) || ctx.input(|i| i.pointer.any_down())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_report::model::Series;

    /// The legend lies where no curve goes, and keeps its place while that is so.
    #[test]
    fn a_legend_lies_beside_the_curves() {
        let size = [0.2, 0.1];
        let curve = |y: [f64; 3]| vec![[0.0, y[0]], [0.3, y[1]], [1.0, y[2]]];
        // two outlets of a pipe: most of the flow goes out of one of them
        let outlets = [curve([0.65, 0.92, 0.95]), curve([0.35, 0.08, 0.05])];
        assert_eq!(legend_corner(&outlets, size, None), Corner::LeftTop);
        // a drag that falls to its answer leaves the usual corner free
        let drag = [curve([1.0, 0.3, 0.2])];
        assert_eq!(legend_corner(&drag, size, None), Corner::RightTop);
        assert_eq!(legend_corner(&drag, size, Some(Corner::LeftBottom)), Corner::LeftBottom, "nothing is under it: it stays");
        assert_eq!(legend_corner(&drag, size, Some(Corner::LeftTop)), Corner::RightTop, "the curve begins under it");
        // a line between two points counts all along it, and a plot full of curves keeps the usual corner
        assert_eq!(legend_corner(&[vec![[0.0, 1.0], [1.0, 1.0]]], size, None), Corner::RightBottom);
        let full: Vec<_> = (0..=20).map(|k| vec![[0.0, k as f64 / 20.0], [1.0, k as f64 / 20.0]]).collect();
        assert_eq!(legend_corner(&full, size, None), Corner::RightTop);
        assert_eq!(legend_corner(&[], size, None), Corner::RightTop);
    }

    /// Every axis has several numbers, at round values with room for them, whatever it goes from and to.
    #[test]
    fn an_axis_has_round_numbers_all_along_it() {
        let at = |bounds: (f64, f64), points: f64, apart: f64| -> Vec<f64> {
            let marks = round_values(GridInput { bounds, base_step_size: (bounds.1 - bounds.0) / points * f64::from(GRID.min) }, apart, "");
            let room = |m: &GridMark| m.step_size * points / (bounds.1 - bounds.0);
            assert!(marks.iter().all(|m| room(m) > 0.999 * apart), "{marks:?}");
            marks.iter().map(|m| m.value).collect()
        };
        let written = |v: &[f64]| -> Vec<String> { fluidcraft_report::plot::labelled(v.to_vec(), &AxisStyle::default()).into_iter().map(|t| t.1).collect() };
        // the drag of a wing section at 0 and 5 degrees, in the chart of a study
        assert_eq!(written(&at((0.009074, 0.010015), 165.0, STACKED)), ["0.0092", "0.0094", "0.0096", "0.0098", "0.01"]);
        assert_eq!(at((-0.5, 15.5), 1000.0, BESIDE), [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0]);
        assert_eq!(at((0.0, 2000.0), 480.0, BESIDE), [0.0, 500.0, 1000.0, 1500.0, 2000.0]);
        assert_eq!(at((-3.0, 1200.0), 200.0, STACKED), [0.0, 250.0, 500.0, 750.0, 1000.0]);
        // an axis with next to no room, or of one value, breaks nothing
        for (bounds, points) in [((0.0, 7.0), 10.0), ((0.0, 7.0), 1.0), ((2.0, 2.0), 100.0)] {
            assert!(round_values(GridInput { bounds, base_step_size: 8.0 * (bounds.1 - bounds.0) / points }, BESIDE, "").len() < 3);
        }
    }

    /// The numbers of a second axis stand at the lines of the first, and are round there too.
    #[test]
    fn a_second_axis_has_round_numbers_at_the_lines_of_the_first() {
        for flip in [false, true] {
            for (first, second) in [((0.0, 1200.0), (0.0131, 0.0274)), ((-3.2, 7.1), (293.15, 341.7)), ((0.0091, 0.01), (-1.3, 0.2)), ((41.0, 43.0), (1.0e5, 1.02e5))] {
                let own = round_beside(first, second, 8, flip);
                let (shown, asked) = (own.1 - own.0, second.1 - second.0);
                assert!(own.0 <= second.0 + 1e-6 * asked && own.1 >= second.1 - 1e-6 * asked && shown < 1.6 * asked, "{first:?} {second:?}: {own:?}");
                let at = |c: f64| {
                    let f = (c - first.0) / (first.1 - first.0);
                    own.0 + if flip { 1.0 - f } else { f } * shown
                };
                let marks: Vec<f64> = ticks(first.0, first.1, 8).into_iter().map(at).collect();
                let step = (marks[1] - marks[0]).abs();
                assert!(marks.iter().all(|v| (v / step - (v / step).round()).abs() < 1e-6), "{first:?} {second:?}: {marks:?}");
                let figure = step / 10f64.powf(step.log10().floor());
                assert!((2.0 * figure - (2.0 * figure).round()).abs() < 1e-6, "{step}");
            }
        }
        // one value on either axis changes nothing
        assert_eq!(round_beside((2.0, 2.0), (0.1, 0.3), 8, false), (0.1, 0.3));
        assert_eq!(round_beside((0.0, 1.0), (0.3, 0.3), 8, false), (0.3, 0.3));
    }

    /// A force plot of a run: `curves` curves that start at about 1000 N and settle near 100 N.
    fn plot(curves: usize) -> Plot {
        let x: Vec<f64> = (1..=400).map(f64::from).collect();
        let series = (0..curves)
            .map(|k| Series { name: format!("Force {k}"), x: x.clone(), y: x.iter().map(|&i| 100.0 + k as f64 + (900.0 * (20.0 - i) / 20.0).max(0.0)).collect(), unit: "N".into() })
            .collect();
        Plot { title: "Drag".into(), x_label: "Iteration".into(), y_label: String::new(), series, history: true, style: Default::default() }
    }

    /// The bounds the plot is in after a few frames of `ctx`.
    fn settle(ctx: &egui::Context, plot: &Plot, frames: usize) -> PlotBounds {
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(900.0, 500.0));
        let mut bounds = None;
        for _ in 0..frames {
            let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| {
                bounds = Some(draw(ui, "test", plot, None, &[], false).inner.bounds);
            });
            // nothing is drawn on screen: the textures the frame made are not wanted
            out.textures_delta.clear();
        }
        bounds.expect("a frame was drawn")
    }

    #[test]
    fn the_range_leaves_out_the_start_up_transient() {
        // the run starts at 1000 N and settles near 100 N: the first tenth of it is clipped, as in the report
        let b = settle(&egui::Context::default(), &plot(2), 4);
        assert!(b.max()[1] < 200.0 && b.min()[1] > 50.0, "{b:?}");
    }

    /// The mouse wheel over a plot moves its curves, but in a page that scrolls it moves the page alone.
    #[test]
    fn the_wheel_leaves_a_plot_in_a_page_where_it_is() {
        for in_a_page in [true, false] {
            let (ctx, p) = (egui::Context::default(), plot(2));
            let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(900.0, 500.0));
            let frame = |events: Vec<egui::Event>| {
                let mut bounds = None;
                let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| {
                    bounds = Some(draw(ui, "test", &p, None, &[], in_a_page).inner.bounds);
                });
                out.textures_delta.clear();
                bounds.expect("a frame was drawn").min()[1]
            };
            (0..3).for_each(|_| _ = frame(vec![egui::Event::PointerMoved(screen.center())]));
            let before = frame(vec![]);
            let (unit, phase, source) = (egui::MouseWheelUnit::Point, egui::TouchPhase::Move, egui::MouseWheelSource::Wheel);
            frame(vec![egui::Event::MouseWheel { unit, delta: egui::vec2(0.0, -200.0), phase, source, modifiers: egui::Modifiers::NONE }]);
            (0..10).for_each(|_| _ = frame(vec![]));
            let after = frame(vec![]);
            assert_eq!(before == after, in_a_page, "from {before} to {after}, in a page: {in_a_page}");
        }
    }

    #[test]
    fn a_curve_hidden_in_the_list_beside_the_plot_leaves_the_range() {
        // more than four curves are named in a list beside the plot
        let ctx = egui::Context::default();
        let mut p = plot(6);
        p.series[0].y.iter_mut().for_each(|y| *y += 5000.0);
        let all = settle(&ctx, &p, 4);
        assert!(all.max()[1] > 5000.0, "{all:?}");
        // what a click on its name does
        ctx.data_mut(|d| d.insert_temp(egui::Id::unique(("plot legend hidden", "test")), vec!["Force 0".to_string()]));
        let without = settle(&ctx, &p, 4);
        assert!(without.max()[1] < 300.0, "{without:?}");
    }

    #[test]
    fn the_list_beside_the_plot_shows_which_curves_are_dashed() {
        // the eleventh and the twelfth have the colours of the first two, and are dashed
        let ctx = egui::Context::default();
        let p = plot(12);
        settle(&ctx, &p, 2);
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(900.0, 500.0));
        let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| {
            draw(ui, "test", &p, None, &[], false);
        });
        out.textures_delta.clear();
        let samples = out.shapes.iter().filter(|s| matches!(&s.shape, egui::Shape::LineSegment { stroke, .. } if stroke.width == 3.0)).count();
        assert_eq!(samples, 10 + 2 * 2, "one line for each of the ten, two dashes for each of the others");
    }

    #[test]
    fn a_locked_range_stays_where_it_was_locked() {
        let mut p = plot(2);
        p.style.y.min = Some(0.0);
        p.style.y.max = Some(2000.0);
        let b = settle(&egui::Context::default(), &p, 4);
        assert_eq!((b.min()[1], b.max()[1]), (0.0, 2000.0));
    }
}
