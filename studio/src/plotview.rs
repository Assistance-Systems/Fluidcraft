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
}

/// Draw `plot` (and `before`, the simplified initialisation run's samples, dimmed) in its style,
/// with `marks` (name, value on the first axis) as dashed lines across it, such as a steady
/// run's residual limits. A sliding window or a locked range holds the view; otherwise it fits
/// the data and can be zoomed and dragged (double-click fits it again). A click on a name in
/// the legend hides or shows its curve.
pub fn draw(ui: &mut egui::Ui, id: &str, plot: &Plot, before: Option<&Plot>, marks: &[(String, f64)], dark: bool) -> egui_plot::PlotResponse<Shown> {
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
    let mut y_axes = vec![AxisHints::new_y().label(label1).formatter(move |m, _| tick_label(value(&fa1, m.value), &fa1))];
    if map2.is_some() {
        y_axes.push(AxisHints::new_y().label(axis_label(plot, Some(Axis::Second))).placement(HPlacement::Right).formatter(move |m, _| tick_label(value(&fs2, from_first(m.value)), &fs2)));
    }
    let palette = |i: usize, own: Option<[u8; 3]>| {
        let c = own.unwrap_or(if dark { fluidcraft_report::plot::PALETTE_DARK } else { fluidcraft_report::plot::PALETTE }[i % 6]);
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
    egui_plot::Plot::new(format!("monitor-{id}"))
        .legend(Legend::default())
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
            if let (true, Some(y0), Some(y1)) = (hold_y, y0, y1) {
                p.set_plot_bounds_y(y0.min(y1)..=y0.max(y1));
            }
            Shown { bounds: p.plot_bounds() }
        })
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
