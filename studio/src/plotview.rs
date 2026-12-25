// SPDX-License-Identifier: AGPL-3.0-or-later
//! A plot tab: a plot of the case (fluidcraft_api::plots) drawn with egui_plot in its style, the
//! same ranges, axes and lines as the pictures fluidcraft_report::plot draws for agents and the
//! HTML report; its data table; and the Axes and Series sections of a plot's panel, which edit a
//! copy of its style that the caller sets with object.set.

use eframe::egui;
use egui::{Color32, RichText};
use egui_plot::{AxisHints, HLine, HPlacement, Legend, Line, LineStyle, PlotBounds, PlotPoints, Points};
use fluidcraft_case::plotstyle::{colour_hex, Axis, AxisStyle, NumberFormat, PlotStyle, SeriesStyle};
use fluidcraft_report::model::Plot;
use fluidcraft_report::plot::{axis_label, drawn, ranges, thin, tick_label};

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

/// Draw `plot` (and `before`, the simplified initialisation run's samples, dimmed) in its style,
/// with `marks` (name, value on the first axis) as dashed lines across it, such as a steady
/// run's residual limits. A sliding window or a locked range holds the view; otherwise it shows
/// the range the report draws (without the run's start-up transient) until you zoom or drag it
/// (a double click gives it back). A click on a name in the legend hides or shows its curve; a
/// plot with many curves has the legend in a list beside it, not over the curves.
pub fn draw(ui: &mut egui::Ui, id: &str, plot: &Plot, before: Option<&Plot>, marks: &[(String, f64)], dark: bool) -> egui_plot::PlotResponse<Shown> {
    let d = drawn(plot);
    let listed: Vec<usize> = (0..plot.series.len()).filter(|&i| d[i].visible).collect();
    let beside = listed.len() > LEGEND_BESIDE;
    if !beside {
        return draw_curves(ui, id, plot, before, marks, dark, false);
    }
    // the curves a click in the list hid are neither drawn nor in the range
    let key = egui::Id::unique(("plot legend hidden", id));
    let hidden: Vec<String> = ui.data(|m| m.get_temp(key)).unwrap_or_default();
    let named: Vec<(&str, Color32, bool)> = listed
        .iter()
        .map(|&i| {
            let c = d[i].rgb(dark);
            (plot.series[i].name.as_str(), Color32::from_rgb(c[0], c[1], c[2]), d[i].dashed)
        })
        .collect();
    let hidden = legend_beside(ui, id, &named, hidden);
    ui.data_mut(|m| m.insert_temp(key, hidden.clone()));
    if hidden.is_empty() {
        return draw_curves(ui, id, plot, before, marks, dark, true);
    }
    let mut view = plot.clone();
    for name in hidden {
        view.style.series.entry(name).or_default().visible = false;
    }
    draw_curves(ui, id, &view, before, marks, dark, true)
}

/// The curves of `draw`; `beside`: their names are listed beside the plot, so it has no legend.
fn draw_curves(ui: &mut egui::Ui, id: &str, plot: &Plot, before: Option<&Plot>, marks: &[(String, f64)], dark: bool, beside: bool) -> egui_plot::PlotResponse<Shown> {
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
            Some((c0, c1, v0, v1, flip))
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
    let mut y_axes = vec![AxisHints::new_y().label(label1.clone()).formatter(move |m, _| tick_label(value(&fa1, m.value), &fa1))];
    if map2.is_some() {
        y_axes.push(AxisHints::new_y().label(axis_label(plot, Some(Axis::Second))).placement(HPlacement::Right).formatter(move |m, _| tick_label(value(&fs2, from_first(m.value)), &fs2)));
    }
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
    let mut plot_widget = egui_plot::Plot::new(format!("monitor-{id}")).grid_spacing(GRID).cursor_color(ui.visuals().weak_text_color());
    if !beside && !named_by_its_axis(&label1, &series, !pre.is_empty() || !marks.is_empty()) {
        plot_widget = plot_widget.legend(Legend::default());
    }
    let shown = plot_widget
        .x_axis_label(axis_label(plot, None))
        .x_axis_formatter(move |m, _| tick_label(value(&fsx, m.value), &fsx))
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
