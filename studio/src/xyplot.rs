// SPDX-License-Identifier: AGPL-3.0-or-later
//! XY plots in Studio: drawn from the fields the scenes show, or from the saved steps of the run
//! the plot names, and worked out again only when the plot, the derived parts or the fields
//! change; and the plot's panel, which picks its parts, horizontal axis, fields and saved steps.
//! (STAR-CCM+: XY Plot; Fluent: Solution XY Plot.)

use crate::fieldview::FieldViews;
use eframe::egui;
use fluidcraft::case::{Monitor, RunKind, XyAxis, XyPlot};
use fluidcraft_api::Session;
use fluidcraft_case::scene::FieldRef;
use fluidcraft_post::FieldInfo;
use fluidcraft_report::model::Plot;
use std::collections::HashMap;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// The XY plots worked out, by plot name: what each was worked out from, the plot and its notes.
#[derive(Default)]
pub struct XyPlots {
    plots: HashMap<String, (String, Plot, Vec<String>)>,
    /// The histograms worked out, the same way.
    histograms: HashMap<String, (String, Plot, Vec<String>)>,
    /// The steps the run the plots read has saved fields of (step, time in s), and when they were
    /// looked up.
    steps: Option<(Instant, Vec<(u64, f64)>)>,
}

impl XyPlots {
    /// XY plot `m` from the fields `views` shows (or the saved steps it names), in its style, and
    /// what it could not draw.
    pub fn plot(&mut self, s: &Session, views: &mut FieldViews, m: &Monitor) -> (Plot, Vec<String>) {
        let Some(xy) = m.xy.as_ref() else { return (empty(m), vec![]) };
        let case = &s.case;
        let key = format!(
            "{:?}|{:?}|{}|{}|{}|{:?}|{}",
            views.fields.as_ref().map(Arc::as_ptr),
            s.run_dir,
            serde_json::to_string(xy).unwrap_or_default(),
            serde_json::to_string(&case.derived_parts).unwrap_or_default(),
            serde_json::to_string(&case.field_functions).unwrap_or_default(),
            case.tunnel.stl,
            case.tunnel.scale
        );
        let fresh = self.plots.get(&m.name).is_some_and(|(k, ..)| *k == key);
        if !fresh {
            let sets = if xy.steps.is_empty() {
                views.fields.clone().map(|f| vec![f]).ok_or_else(|| "Run the case to see the plot: it shows the fields of the flow.".to_string())
            } else {
                fluidcraft_api::xyplot::sources(s, xy, None)
            };
            let (meshes, geometry) = (views.part_meshes(case), views.part_geometry(case));
            let drawn = sets.and_then(|sets| fluidcraft_api::xyplot::plot_with(case, m, &sets, &meshes, &geometry)).unwrap_or_else(|e| (empty(m), vec![e]));
            self.plots.insert(m.name.clone(), (key, drawn.0, drawn.1));
        }
        let (_, plot, notes) = &self.plots[&m.name];
        // its style and name as they are now: they need nothing worked out again
        (Plot { title: m.name.clone(), style: m.style.clone(), ..plot.clone() }, notes.clone())
    }

    /// Histogram plot `m` from the fields `views` shows (or the saved step it names), in its
    /// style, and what it left out; worked out again only when it, the derived parts, the field
    /// functions or the fields change.
    pub fn histogram(&mut self, s: &Session, views: &FieldViews, m: &Monitor) -> (Plot, Vec<String>) {
        let Some(h) = m.histogram.as_ref() else { return (empty(m), vec![]) };
        let case = &s.case;
        let key = format!(
            "{:?}|{:?}|{}|{}|{}|{}",
            views.fields.as_ref().map(Arc::as_ptr),
            s.run_dir,
            serde_json::to_string(h).unwrap_or_default(),
            serde_json::to_string(&case.derived_parts).unwrap_or_default(),
            serde_json::to_string(&case.field_functions).unwrap_or_default(),
            serde_json::to_string(&case.setup.regions).unwrap_or_default()
        );
        if !self.histograms.get(&m.name).is_some_and(|(k, ..)| *k == key) {
            let set = if h.run.is_none() && h.step.is_none() {
                views.fields.clone().ok_or_else(|| "Run the case to see the plot: it shows the fields of the flow.".to_string())
            } else {
                fluidcraft_api::histogram::source(s, h)
            };
            let drawn = set.and_then(|set| fluidcraft_api::histogram::plot(case, m, &set)).map(|(p, _, notes)| (p, notes)).unwrap_or_else(|e| (empty(m), vec![e]));
            self.histograms.insert(m.name.clone(), (key, drawn.0, drawn.1));
        }
        let (_, plot, notes) = &self.histograms[&m.name];
        (Plot { title: m.name.clone(), style: m.style.clone(), ..plot.clone() }, notes.clone())
    }

    /// The steps the run that XY plots read has saved fields of, looked up every few seconds.
    fn saved_steps(&mut self, s: &Session) -> Vec<(u64, f64)> {
        match &self.steps {
            Some((at, v)) if at.elapsed() < Duration::from_secs(3) => v.clone(),
            _ => {
                let v = fluidcraft_api::xyplot::saved_steps(s);
                self.steps = Some((Instant::now(), v.clone()));
                v
            }
        }
    }

    /// An XY plot's settings in its panel: the parts it is taken on, its horizontal axis, its
    /// fields (from `catalog`) and the saved steps it draws. Returns the plot as changed, to set
    /// through the command layer.
    pub fn panel(&mut self, ui: &mut egui::Ui, s: &Session, catalog: &[FieldInfo], xy: &XyPlot) -> Option<XyPlot> {
        let mut x = xy.clone();
        let choices = fluidcraft_api::xyplot::part_choices(&s.case);
        let saved = self.saved_steps(s);
        // a steady run saves iterations, which have no time
        let steady = s.case.solver.method.run_kind() == RunKind::Steady;
        let counted = if steady { "iteration" } else { "step" };
        egui::Grid::new("xy plot").num_columns(2).striped(true).spacing([12.0, 6.0]).show(ui, |ui| {
            // not the glossary's Part (the object in the tunnel)
            ui.label("Parts").on_hover_text("What the values are taken on: line probes and derived surfaces (Derived parts), and boundaries");
            ui.vertical(|ui| {
                if choices.is_empty() {
                    ui.weak("Add a line probe or a section plane under Derived parts");
                }
                for (name, what) in &choices {
                    let mut on = x.parts.contains(name);
                    if ui.checkbox(&mut on, name.as_str()).on_hover_text(*what).changed() {
                        toggle(&mut x.parts, name, on);
                    }
                }
                // a part the case no longer has: it can be taken off
                for name in xy.parts.iter().filter(|p| !choices.iter().any(|c| &c.0 == *p)) {
                    let mut on = true;
                    if ui.checkbox(&mut on, format!("{name} (not in the case)")).on_hover_text("No line probe, derived part or boundary has this name: untick it").changed() {
                        toggle(&mut x.parts, name, false);
                    }
                }
            });
            ui.end_row();
            crate::app::field(ui, "Horizontal axis");
            ui.horizontal(|ui| {
                for a in XyAxis::ALL {
                    let (text, tip) = match a {
                        XyAxis::Distance => ("Distance", "Along a line probe from its start; a surface or boundary is plotted against X"),
                        XyAxis::X => ("X", "The X coordinate of each point"),
                        XyAxis::Y => ("Y", "The Y coordinate of each point"),
                        XyAxis::Z => ("Z", "The Z coordinate of each point"),
                    };
                    ui.selectable_value(&mut x.x, a, text).on_hover_text(tip);
                }
            });
            ui.end_row();
            crate::app::field(ui, "Fields").on_hover_text("A series for each field on each part");
            ui.vertical(|ui| {
                let cx = crate::scene_editor::Context {
                    catalog,
                    surfaces: &[],
                    parts: &[],
                    centre: [0.0; 3],
                    size: 1.0,
                    speed: 1.0,
                    domain: None,
                    reports: &[],
                    ranges: &[],
                    symmetry: &[],
                    inlets_inside: None,
                };
                let mut gone = None;
                for (i, f) in x.fields.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        crate::scene_editor::field_picker(ui, &format!("xy field {i}"), f, &cx, false, true);
                        if ui.small_button("Remove").clicked() {
                            gone = Some(i);
                        }
                    });
                }
                if let Some(i) = gone {
                    x.fields.remove(i);
                }
                if ui.button("Add field").on_hover_text("Another series on each part: pick its field in the list").clicked() {
                    let next = ["Pressure", "Velocity", "Turbulent kinetic energy"].into_iter().find(|n| !x.fields.iter().any(|f| f.name == *n)).unwrap_or("Pressure");
                    x.fields.push(FieldRef::new(next));
                }
            });
            ui.end_row();
            crate::app::field(ui, "Saved steps").on_hover_text("Saved steps of the run, a series each, to see a profile develop; none: the flow as it is now");
            ui.vertical(|ui| {
                if saved.is_empty() {
                    ui.weak("None saved: the plot shows the flow as it is. Save fields in the Solver panel saves steps to compare.");
                }
                for (step, time) in &saved {
                    let mut on = x.steps.contains(step);
                    let mut tick = ui.checkbox(&mut on, format!("{counted} {step}"));
                    if !steady {
                        tick = tick.on_hover_text(format!("t = {time:.4} s"));
                    }
                    if tick.changed() {
                        x.steps.retain(|k| k != step);
                        if on {
                            x.steps.push(*step);
                            x.steps.sort_unstable();
                        }
                    }
                }
                // steps the run did not save (another run's)
                for step in xy.steps.iter().filter(|k| !saved.iter().any(|(s, _)| s == *k)) {
                    let mut on = true;
                    if ui.checkbox(&mut on, format!("{counted} {step} (not saved by the run)")).changed() {
                        x.steps.retain(|k| k != step);
                    }
                }
            });
            ui.end_row();
        });
        (x != *xy).then_some(x)
    }
}

/// A plot of `m` with no series yet.
fn empty(m: &Monitor) -> Plot {
    let x_label = m.xy.as_ref().map_or("", |xy| xy.x.label()).to_string();
    Plot { title: m.name.clone(), x_label, y_label: String::new(), series: vec![], history: false, style: m.style.clone() }
}

/// Put `name` in `list` (at its end) or take it out.
fn toggle(list: &mut Vec<String>, name: &str, on: bool) {
    list.retain(|p| p != name);
    if on {
        list.push(name.to_string());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_api::execute;
    use fluidcraft_case::field::CellType;
    use fluidcraft_post::{Field, FieldKind, FieldSet, Zone, ZoneMesh};
    use serde_json::json;

    /// A lattice of 0.25 m cells over 2 × 1 × 1 m whose velocity along X is `k` times X.
    fn flow(k: f64) -> Arc<FieldSet> {
        let (dims, h) = ([8usize, 4, 4], 0.25);
        let n = dims.iter().product::<usize>();
        let vel: Vec<f64> = (0..n).flat_map(|c| [k * ((c % dims[0]) as f64 + 0.5) * h, 0.0, 0.0]).collect();
        let mesh = ZoneMesh::Lattice { dims, origin: [0.0; 3], spacing: h };
        let z = Zone { name: "Tunnel".into(), mesh, transform: Default::default(), mask: Arc::new(vec![CellType::Active; n]), fields: vec![Field::new("Velocity", "m/s", FieldKind::Vector, vel)] };
        Arc::new(FieldSet { zones: vec![z], ..Default::default() })
    }

    #[test]
    fn a_histogram_is_worked_out_from_the_fields_and_again_only_when_they_or_it_change() {
        let mut s = Session::default();
        execute(&mut s, "plot.add", json!({"type": "histogram", "name": "Speeds", "field": {"name": "Velocity", "component": "x"}, "bins": 4, "weighting": "volume"})).unwrap();
        let mut m = s.case.monitors.by_name("Speeds").unwrap().clone();
        let (mut views, mut plots) = (FieldViews::default(), XyPlots::default());
        let (p, notes) = plots.histogram(&s, &views, &m);
        assert!(p.series.is_empty() && notes[0].starts_with("Run the case"), "{notes:?}");
        // a lattice of 8 x 4 x 4 cells of 0.25 m, whose speed grows from 0.125 to 1.875 along X
        views.set_fields(flow(1.0));
        let (p, notes) = plots.histogram(&s, &views, &m);
        assert!(notes.is_empty(), "{notes:?}");
        // steps: 4 bins, 2 points each, and the two ends
        assert_eq!((p.series.len(), p.series[0].x.len()), (1, 10), "{:?}", p.series);
        let volume: f64 = 8.0 * 4.0 * 4.0 * 0.25f64.powi(3);
        let bin_volumes: Vec<f64> = (0..4).map(|k| p.series[0].y[1 + 2 * k]).collect();
        assert!((bin_volumes.iter().sum::<f64>() - volume).abs() < 1e-9 && bin_volumes.iter().all(|v| (v - volume / 4.0).abs() < 1e-9), "{bin_volumes:?}");
        assert_eq!((p.x_label.as_str(), p.y_label.as_str()), ("Velocity: x [m/s]", "volume [m³]"));
        // a new style is the plot's at once; new fields work it out again
        m.style.title = "Spread".into();
        assert_eq!(plots.histogram(&s, &views, &m).0.style.title, "Spread");
        views.set_fields(flow(2.0));
        let (p, _) = plots.histogram(&s, &views, &m);
        assert!((p.series[0].x[0] - 0.25).abs() < 1e-9 && (p.series[0].x.last().unwrap() - 3.75).abs() < 1e-9, "{:?}", p.series[0].x);
    }

    #[test]
    fn an_xy_plot_follows_the_fields_and_is_worked_out_again_only_when_they_or_it_change() {
        let mut s = Session::default();
        execute(&mut s, "derived_part.add", json!({"part": {"name": "Line", "shape": {"type": "line", "from": [0.25, 0.5, 0.5], "to": [1.75, 0.5, 0.5], "points": 7}}})).unwrap();
        execute(&mut s, "plot.add", json!({"type": "xy", "name": "Profile", "parts": ["Line"]})).unwrap();
        let mut m = s.case.monitors.by_name("Profile").unwrap().clone();
        let (mut views, mut xy) = (FieldViews::default(), XyPlots::default());
        // before a run: nothing to draw, and why
        let (p, notes) = xy.plot(&s, &mut views, &m);
        assert!(p.series.is_empty() && notes[0].starts_with("Run the case"), "{notes:?}");
        // the speed along the line, against the distance from its start
        views.set_fields(flow(1.0));
        let (p, notes) = xy.plot(&s, &mut views, &m);
        assert!(notes.is_empty(), "{notes:?}");
        assert_eq!((p.x_label.as_str(), p.series.len(), p.series[0].x.len()), ("Distance [m]", 1, 7));
        let y = &p.series[0].y;
        assert!((y[0] - 0.25).abs() < 1e-9 && (y[6] - 1.75).abs() < 1e-9 && y.windows(2).all(|w| w[0] < w[1]), "{y:?}");
        // a new style is the plot's at once, from what was worked out
        let key = xy.plots["Profile"].0.clone();
        m.style.title = "Wake".into();
        assert_eq!(xy.plot(&s, &mut views, &m).0.style.title, "Wake");
        assert_eq!(xy.plots["Profile"].0, key);
        // new fields, or another axis, are worked out again
        views.set_fields(flow(2.0));
        assert!((xy.plot(&s, &mut views, &m).0.series[0].y[6] - 3.5).abs() < 1e-9);
        m.xy.as_mut().unwrap().x = XyAxis::X;
        let (p, _) = xy.plot(&s, &mut views, &m);
        assert_eq!(p.x_label, "X [m]");
        assert!((p.series[0].x[0] - 0.25).abs() < 1e-9, "{:?}", p.series[0].x);
    }

    #[test]
    fn a_steady_runs_saved_fields_are_iterations() {
        let mut s = Session::default();
        let words = |s: &Session| {
            let mut xy = XyPlots { steps: Some((Instant::now(), vec![(10, 10.0), (20, 20.0)])), ..Default::default() };
            let plot = XyPlot { steps: vec![20, 30], ..Default::default() };
            let drawn = crate::app::texts_on(400.0, |ui| {
                xy.panel(ui, s, &[], &plot);
            });
            drawn.into_iter().map(|(text, _)| text).collect::<Vec<_>>()
        };
        let has = |w: &[String], text: &str| w.iter().any(|x| x == text);
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
        let w = words(&s);
        assert!(has(&w, "iteration 10") && has(&w, "iteration 20") && has(&w, "iteration 30 (not saved by the run)"), "{w:?}");
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
        assert!(has(&words(&s), "step 10"));
    }
}
