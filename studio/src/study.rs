// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Study tab: what to vary and which values, what the runs take before any of them is started,
//! and what they gave: a chart, the lowest and the highest value, and a row for each run with its
//! flow and its set-up a click away. It drives the same `study.*` commands an agent uses; each run
//! is one of the case's own, in the Runs tab with the others.

use crate::preflight::{error_text, ok_text, warning_text};
use crate::runs::{heading, row_clicked};
use eframe::egui::{self, RichText};
use fluidcraft_api::changes::{self, Changed};
use fluidcraft_api::meshstudy::{self, MeshStudy};
use fluidcraft_api::report_table::number;
use fluidcraft_api::study::{self, quoted, Input, Longer, ReportsSince, StudyProgress, WIND_FROM};
use fluidcraft_api::{execute, runs, Session};
use fluidcraft_case::units::{self, Dim, Quantity};
use fluidcraft_case::wind::named_bearing;
use fluidcraft_report::study::{axes, chart, Design, Outcome, Parameter, Setting, Variant};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::time::{Duration, Instant};

/// How long a table of values has to rest before the plan is made again, once making it has shown
/// to take long.
const REST: Duration = Duration::from_millis(400);

/// What was asked for in the tab.
#[derive(Clone, Debug, PartialEq)]
pub enum Ask {
    /// `study.start` with these parameters.
    Start(Value),
    /// Give the runs that had not settled more time.
    Longer(Longer),
    /// Run it once more, for the reports that were added or changed since.
    Again,
    Stop,
    /// Look at the flow this run ended with.
    Flow(u32),
    /// Make its set-up the case's.
    SetUp(u32),
    Folder(PathBuf),
    /// Write the study as a page to this file.
    Report(PathBuf),
    /// The table went to the clipboard, with this many runs.
    Copied(usize),
}

/// An input to vary, with its values as they were given.
#[derive(Clone, Debug, PartialEq)]
struct Row {
    key: String,
    values: Given,
}

#[derive(Clone, Debug, PartialEq)]
enum Given {
    /// Numbers as typed: "5, 10, 20", "10..30 step 5", "36, 72 km/h".
    Typed(String),
    /// Those picked of the input's choices.
    Picked(Vec<Setting>),
    /// The files to try in place of the part's.
    Files(Vec<PathBuf>),
}

impl Given {
    /// The values `v` of `input`, as the tab shows them.
    fn of(input: &Input, v: &[Setting]) -> Given {
        if !input.choices.is_empty() {
            return Given::Picked(v.to_vec());
        }
        if input.key.ends_with("/file") {
            return Given::Files(v.iter().filter_map(|s| if let Setting::Text(t) = s { Some(t.into()) } else { None }).collect());
        }
        Given::Typed(list(v))
    }

    /// The values, in the unit of `input`.
    fn read(&self, input: &Input) -> Result<Vec<Setting>, String> {
        match self {
            Given::Typed(t) => {
                // (what the case has, also where a line shows less of its digits: its run is not made again)
                let has = input.now.as_ref().and_then(Setting::number);
                let own = |v: Setting| match (v.number(), has) {
                    (Some(x), Some(has)) if short(x) == short(has) => Setting::Number(has),
                    _ => v,
                };
                Ok(read_typed(t, input)?.into_iter().map(own).collect())
            }
            Given::Picked(v) if v.is_empty() => Err("tick the ones to try".into()),
            // in the order of the choices, whatever order they were ticked in
            Given::Picked(v) => Ok(input.choices.iter().filter(|c| v.contains(c)).cloned().collect()),
            Given::Files(v) if v.is_empty() => Err("add the files to try".into()),
            Given::Files(v) => Ok(v.iter().map(|p| Setting::Text(p.to_string_lossy().into_owned())).collect()),
        }
    }
}

/// Value `v` of `input` as `study.plan` takes it: a number with its unit, "72 km/h".
fn given(v: Setting, input: &Input) -> Setting {
    match v {
        Setting::Number(x) if !input.unit.is_empty() => Setting::Text(format!("{x} {}", input.unit)),
        v => v,
    }
}

/// Values in a line: "5, 10, 20".
fn list(v: &[Setting]) -> String {
    let one = |s: &Setting| match s {
        Setting::Number(x) => short(*x),
        Setting::Text(t) => t.clone(),
    };
    v.iter().map(one).collect::<Vec<_>>().join(", ")
}

/// A number for a values list: at most seven digits, no trailing zeros.
fn short(x: f64) -> String {
    let r: f64 = format!("{x:.6e}").parse().unwrap_or(x);
    if r != 0.0 && !(1e-4..1e7).contains(&r.abs()) {
        format!("{r:e}")
    } else {
        r.to_string()
    }
}

/// The values typed for an input in `unit`, each a number in it: a list ("5, 10, 20", "0,5 1,5",
/// "36, 72 km/h") or a range, with how far apart they are ("10..30 step 5") or how many ("0..30 / 4"
/// is four, evenly apart). A design's own parameters have no unit here and take one each ("40 mm").
fn read_values(text: &str, unit: &str) -> Result<Vec<Setting>, String> {
    let text = text.trim();
    let Some((from, rest)) = text.split_once("..") else {
        let mut parts: Vec<(String, String)> = split(text).iter().map(|t| number_and_unit(t)).collect();
        if parts.is_empty() {
            return Err("type the values to try, such as 5, 10, 20".into());
        }
        // "5, 10, 20 km/h": the unit goes for all of them
        let last = parts.last().map(|p| p.1.clone()).unwrap_or_default();
        if parts.iter().rev().skip(1).all(|p| p.1.is_empty()) {
            parts.iter_mut().for_each(|p| p.1 = last.clone());
        }
        return parts.iter().map(|(n, u)| value(n, u, unit)).collect();
    };
    if let Some(at) = rest.to_ascii_lowercase().find("step") {
        return stepped(number_and_unit(from), number_and_unit(&rest[..at]), number_and_unit(&rest[at + 4..]), unit);
    }
    let how = || "say how far apart the values are: 10..30 step 5".to_string();
    let (to, typed) = rest.rsplit_once('/').ok_or_else(how)?;
    let ((from, to), typed) = ((from.trim(), to.trim()), typed.trim());
    let count: usize = typed.parse().ok().filter(|n| *n > 0).ok_or_else(|| match units::read_number(typed) {
        Ok(x) if x > 0.0 => format!("a number after / is how many values there are. For one every {typed}: {from}..{to} step {typed}"),
        _ => how(),
    })?;
    let ((a, mut ua), (b, ub)) = (number_and_unit(from), number_and_unit(to));
    if ua.is_empty() {
        ua = ub.clone();
    }
    let number = |n: &str, u: &str| match value(n, u, unit)? {
        Setting::Number(x) => Ok(x),
        Setting::Text(t) => Err(format!("a range takes plain numbers, not {t}")),
    };
    fluidcraft_report::study::Values::Range { from: number(&a, &ua)?, to: number(&b, &ub)?, count }.expand()
}

/// The values `from`, `from` + `step` and so on up to `to`, each a number with its unit as typed
/// ("10..30 step 5", "36..72 km/h step 18"), in `unit`. They are counted in the unit they are typed in,
/// since a step of 10 °C is not the temperature 10 °C.
fn stepped(from: (String, String), to: (String, String), step: (String, String), unit: &str) -> Result<Vec<Setting>, String> {
    let units: Vec<&String> = [&to.1, &from.1, &step.1].into_iter().filter(|u| !u.is_empty()).collect();
    let typed = units.first().map_or("", |u| u.as_str());
    if units.iter().any(|u| *u != typed) {
        return Err("give the range and its step in one unit, such as 36..72 km/h step 18".into());
    }
    let (a, b) = (units::read_number(&from.0)?, units::read_number(&to.0)?);
    let step = units::read_number(&step.0).ok().map(f64::abs).filter(|s| *s > 0.0).ok_or("say how far apart the values are: 10..30 step 5")?;
    // as many as there is room for (a hair more, for steps such as 0.1)
    let n = ((b - a).abs() / step + 1e-6).floor();
    if n >= 1000.0 {
        return Err(format!("{n:.0} steps are too many"));
    }
    (0..=n as usize).map(|k| value(&format!("{:.12e}", a + (b - a).signum() * step * k as f64), typed, unit)).collect()
}

/// The values typed for `input` ([`read_values`]); a wind goes by its name too ("north, south-west").
fn read_typed(text: &str, input: &Input) -> Result<Vec<Setting>, String> {
    let parts = split(text);
    if input.key != WIND_FROM || !parts.iter().any(|t| named_bearing(t).is_some()) {
        return read_values(text, &input.unit);
    }
    let degrees: Vec<String> = parts.iter().map(|t| named_bearing(t).map_or_else(|| t.clone(), |d| d.to_string())).collect();
    read_values(&degrees.join("; "), &input.unit)
}

/// The values of a list, apart: by semicolons when it has any; else by a comma with a space after
/// it, and by a space with a number after it, so a comma inside a number is its decimal mark
/// ("0,5 1,5"). A text with commas alone ("5,10,20") is parted by them.
pub(crate) fn split(text: &str) -> Vec<String> {
    if text.contains(';') {
        return text.split(';').map(str::trim).filter(|t| !t.is_empty()).map(String::from).collect();
    }
    let c: Vec<char> = text.chars().collect();
    let mut parts = vec![String::new()];
    for (i, &x) in c.iter().enumerate() {
        let next = c[i + 1..].iter().find(|x| !x.is_whitespace());
        let ends = x == ',' && c.get(i + 1).is_none_or(|n| n.is_whitespace()) || x.is_whitespace() && next.is_some_and(|n| n.is_ascii_digit() || "+-.".contains(*n));
        match ends {
            true => parts.push(String::new()),
            false => parts.last_mut().expect("one at least").push(x),
        }
    }
    let parts: Vec<String> = parts.iter().map(|p| p.trim().to_string()).filter(|p| !p.is_empty()).collect();
    let commas = |t: &String| t.matches(',').count();
    let alone = parts.len() == 1;
    parts
        .iter()
        .flat_map(|p| if commas(p) > 1 || alone && commas(p) == 1 { p.split(',').map(|t| t.trim().to_string()).collect() } else { vec![p.clone()] })
        .filter(|t| !t.is_empty())
        .collect()
}

/// "36 km/h" as "36" and "km/h".
fn number_and_unit(t: &str) -> (String, String) {
    let t = t.trim();
    // (the e of 1e-5 is a part of the number)
    let exponent = |i: usize| t[i..].starts_with(['e', 'E']) && t[i + 1..].starts_with(|c: char| c.is_ascii_digit() || c == '-' || c == '+');
    let end = t.char_indices().find(|&(i, c)| (c.is_alphabetic() && !exponent(i)) || c.is_whitespace() || "°%/".contains(c)).map_or(t.len(), |x| x.0);
    (t[..end].to_string(), t[end..].trim().to_string())
}

/// The number `n` given in `u`, in `unit`.
fn value(n: &str, u: &str, unit: &str) -> Result<Setting, String> {
    let x = units::read_number(n)?;
    if u.is_empty() || u == unit {
        return Ok(Setting::Number(x));
    }
    let q = Quantity::parse(&format!("{x} {u}"))?;
    if unit.is_empty() && q.dim != Dim::NONE {
        return Ok(Setting::Text(format!("{x} {u}")));
    }
    let want = units::parse_unit(unit)?.1;
    if q.dim != want {
        return Err(units::mismatch(q.dim, want, unit));
    }
    let x = units::from_si(q.si, unit)?;
    Ok(Setting::Number(format!("{x:.12e}").parse().unwrap_or(x)))
}

/// The values typed as `text` in unit `was`, typed in unit `is`: "10, 20" of m/s as "36, 72" of km/h.
fn in_unit(text: &str, was: &str, is: &str) -> String {
    let one = |v: Setting| match v {
        Setting::Number(x) => Some(Setting::Number(units::from_si(units::to_si(x, was).ok()?, is).ok()?)),
        v => Some(v),
    };
    let values = || read_values(text, was).ok()?.into_iter().map(one).collect::<Option<Vec<_>>>();
    if was == is { None } else { values() }.map_or_else(|| text.to_string(), |v| list(&v))
}

/// Where a number's "Try several values…" leaves its node and field.
pub fn asked_id() -> egui::Id {
    egui::Id::unique("study-of-a-number-asked")
}

/// What the plan was made from: the inputs as given, the case's revision and how many runs the
/// case has.
type PlanKey = (String, u64, usize);

/// Add a row for input `key` with the values the input starts with, unless there is one.
fn add(rows: &mut Vec<Row>, inputs: &[Input], key: &str) {
    if rows.iter().any(|r| r.key == key) {
        return;
    }
    if let Some(i) = inputs.iter().find(|i| i.key == key) {
        rows.push(Row { key: key.into(), values: Given::of(i, &i.start) });
    }
}

#[derive(Default)]
pub struct StudyTab {
    rows: Vec<Row>,
    one_at_a_time: bool,
    /// The rows are the user's: they no longer follow the case and its last study.
    touched: bool,
    /// What the case can vary, in the units you prefer, and the case's revision when it was looked up.
    inputs: Vec<Input>,
    inputs_at: Option<u64>,
    /// The last plan (`study.plan`), or why it could not be made.
    plan: Option<(PlanKey, Result<Value, String>)>,
    /// How long making it took, and when the inputs changed last.
    took: Duration,
    changed: Option<(PlanKey, Instant)>,
    /// The study at hand and what came out, read again when it or the case moved on.
    shown: Option<([u64; 3], StudyProgress)>,
    /// What gives its runs that had not settled more time.
    longer: Option<Longer>,
    /// What was changed in the case since its runs were made.
    since: Vec<Changed>,
    /// The reports that were added or changed since, and what it takes to have them as they are now.
    reports: Option<ReportsSince>,
    /// The report the chart is of, and the input along its axis.
    goal: Option<String>,
    along: usize,
    picked: Option<String>,
    /// What the runs say of the mesh of the one picked, and its number.
    mesh: Option<(u32, Option<MeshStudy>)>,
}

impl StudyTab {
    /// Another case is open.
    pub fn reset(&mut self) {
        *self = StudyTab::default();
    }

    /// Add input `key` with values around the one the case has. The first row, while it is as the
    /// tab made it, gives way to it.
    pub fn add_input(&mut self, s: &mut Session, key: &str) {
        self.update_inputs(s);
        if !self.touched {
            self.rows.clear();
        }
        self.touched = true;
        add(&mut self.rows, &self.inputs, key);
    }

    /// Look up what the case can vary, when it can have become something else. Rows that nobody has
    /// touched are those of the case's last study, or of what most studies vary first.
    fn update_inputs(&mut self, s: &mut Session) {
        let at = Some(s.revision());
        if self.inputs_at == at && !self.inputs.is_empty() {
            return;
        }
        s.find_study();
        let size = s.part.as_ref().map(|p| p.size.iter().fold(0.0, |a: f64, b| a.max(*b)) * s.case.tunnel.scale);
        let inputs = study::inputs(&s.case, size).into_iter().map(Input::in_preferred_units).collect();
        let before = std::mem::replace(&mut self.inputs, inputs);
        self.inputs_at = at;
        // (an input that is gone goes from the study too)
        self.rows.retain(|r| self.inputs.iter().any(|i| i.key == r.key));
        for r in &mut self.rows {
            let of = |all: &[Input]| all.iter().find(|i| i.key == r.key).map(|i| i.unit.clone());
            if let (Given::Typed(t), Some(was), Some(is)) = (&mut r.values, of(&before), of(&self.inputs)) {
                *t = in_unit(t, &was, &is);
            }
        }
        if self.touched {
            return;
        }
        let kept = s.study.as_ref().map(|h| h.progress(|p| (study::to_read(&p.spec.parameters, &[]).0, p.spec.design)));
        let (params, design) = kept.unwrap_or_default();
        let row = |p: &Parameter| Some(Row { key: p.key.clone(), values: Given::of(self.inputs.iter().find(|i| i.key == p.key)?, &p.values.expand().ok()?) });
        self.rows = params.iter().filter_map(row).collect();
        self.one_at_a_time = design == Design::OneAtATime;
        if self.rows.is_empty() {
            if let Some(i) = self.inputs.first() {
                add(&mut self.rows, &self.inputs, &i.key);
            }
        }
    }

    /// The study as `study.plan` and `study.start` take it, or what is wrong with a row.
    fn params(&self) -> Result<Value, String> {
        let row = |r: &Row| {
            let i = self.inputs.iter().find(|i| i.key == r.key).ok_or_else(|| format!("the case has no {} any more", r.key))?;
            let values = r.values.read(i).map_err(|e| format!("{}: {e}", i.label))?;
            Ok(json!({"key": r.key, "values": values.into_iter().map(|v| given(v, i)).collect::<Vec<_>>()}))
        };
        let rows: Vec<Value> = self.rows.iter().map(row).collect::<Result<_, String>>()?;
        if rows.is_empty() {
            return Err("Add an input to vary.".into());
        }
        Ok(json!({"parameters": rows, "design": if self.one_at_a_time { "one_at_a_time" } else { "full" }}))
    }

    /// Make the plan again when what it was made from has changed; one that takes long, when the
    /// typing rests.
    fn update_plan(&mut self, s: &mut Session, params: &Result<Value, String>, ctx: &egui::Context) {
        let runs = self.shown.as_ref().map_or(0, |x| x.1.outcomes.len());
        let key = (format!("{params:?}"), s.revision(), runs);
        if self.plan.as_ref().is_some_and(|p| p.0 == key) {
            return;
        }
        if self.changed.as_ref().is_none_or(|c| c.0 != key) {
            self.changed = Some((key.clone(), Instant::now()));
        }
        let rested = self.changed.as_ref().map_or(REST, |c| c.1.elapsed());
        if self.took > Duration::from_millis(50) && rested < REST {
            ctx.request_repaint_after(REST - rested);
            return;
        }
        let began = Instant::now();
        let plan = params.clone().and_then(|p| execute(s, "study.plan", p).map(|o| o.json).map_err(|e| e.message));
        self.took = began.elapsed();
        self.plan = Some((key, plan));
    }

    /// Draw the tab. Returns what was asked for.
    pub fn show(&mut self, ui: &mut egui::Ui, s: &mut Session) -> Option<Ask> {
        self.update_inputs(s);
        self.update_study(s);
        let mut ask = None;
        egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
            ui.add_space(4.0);
            ui.label(RichText::new("Try several values of one or more of the case's inputs. Each run is made of a copy of the case, which itself does not change, and is kept with the case's other runs.").weak());
            ui.add_space(6.0);
            self.table(ui);
            let params = self.params();
            self.update_plan(s, &params, ui.ctx());
            ui.add_space(4.0);
            ask = self.start(ui, s, &params);
            if self.shown.is_some() {
                ui.add_space(6.0);
                ui.separator();
                if let Some(a) = self.results(ui, s) {
                    ask = Some(a);
                }
            }
        });
        ask
    }

    /// The inputs with their values.
    fn table(&mut self, ui: &mut egui::Ui) {
        let (inputs, rows) = (&self.inputs, &mut self.rows);
        let taken: Vec<String> = rows.iter().map(|r| r.key.clone()).collect();
        let mut remove = None;
        let mut touched = false;
        egui::Grid::new("study inputs").num_columns(4).spacing([12.0, 6.0]).show(ui, |ui| {
            ui.strong("Vary");
            ui.strong("Values to try");
            ui.end_row();
            for (n, r) in rows.iter_mut().enumerate() {
                let Some(i) = inputs.iter().find(|i| i.key == r.key) else { continue };
                let menu = ui.menu_button(format!("{} ▾", i.label), |ui| pick(ui, inputs, &taken));
                if let Some(k) = menu.inner.flatten() {
                    if let Some(i) = inputs.iter().find(|i| i.key == k) {
                        *r = Row { key: k, values: Given::of(i, &i.start) };
                        touched = true;
                    }
                }
                menu.response.on_hover_text(now(i));
                touched |= values(ui, n, i, &mut r.values);
                if ui.small_button("Remove").on_hover_text("Leave this input as the case has it").clicked() {
                    remove = Some(n);
                }
                ui.end_row();
            }
        });
        if let Some(n) = remove {
            rows.remove(n);
            touched = true;
        }
        ui.horizontal(|ui| {
            let more = if taken.is_empty() { "Pick what to vary ▾" } else { "Vary one more ▾" };
            if let Some(k) = ui.menu_button(more, |ui| pick(ui, inputs, &taken)).inner.flatten() {
                add(rows, inputs, &k);
                touched = true;
            }
            if rows.len() > 1 {
                ui.separator();
                touched |= ui.radio_value(&mut self.one_at_a_time, false, "Every combination").on_hover_text("Every value of each input with every value of the others").changed();
                let one = ui.radio_value(&mut self.one_at_a_time, true, "One input at a time");
                touched |= one
                    .on_hover_text(
                        "The middle value of each input together, then each input through its values with the others in the middle: fewer runs, and what each does on its own",
                    )
                    .changed();
            }
        });
        self.touched |= touched;
    }

    /// What the runs take, and the button that starts them.
    fn start(&mut self, ui: &mut egui::Ui, s: &Session, params: &Result<Value, String>) -> Option<Ask> {
        let mut ask = None;
        let running = s.study.as_ref().is_some_and(|h| h.running());
        let plan = self.plan.as_ref().map(|p| &p.1);
        let cannot = plan
            .and_then(|p| p.as_ref().ok())
            .and_then(|p| p["variants"].as_array()?.iter().find_map(|v| Some(format!("{} cannot run: {}", v["in_words"].as_str()?, v["cannot_run"].as_str()?))));
        ui.horizontal(|ui| {
            let why = if running {
                Some("This study is running: stop it first, or wait for it".to_string())
            } else if s.running() {
                Some("The case is running: stop it first, or wait for it".into())
            } else {
                s.missing_for_run().or_else(|| cannot.clone()).or_else(|| params.as_ref().err().cloned()).or_else(|| plan.and_then(|p| p.as_ref().err().cloned()))
            };
            let start = ui.add_enabled(why.is_none() && plan.is_some(), egui::Button::new(RichText::new("Run the study").strong()));
            if start.on_disabled_hover_text(why.unwrap_or_default()).clicked() {
                ask = params.clone().ok().map(Ask::Start);
            }
            match plan {
                // (how long the one that runs still takes stands with it)
                _ if running => {}
                Some(Ok(p)) => {
                    ui.label(takes(p));
                }
                Some(Err(e)) => {
                    ui.colored_label(error_text(ui), e);
                }
                None => {
                    ui.weak("…");
                }
            }
        });
        if let Some(c) = cannot {
            ui.colored_label(error_text(ui), c);
        } else if let Some(tight) =
            plan.and_then(|p| p.as_ref().ok()).and_then(|p| p["variants"].as_array()?.iter().find_map(|v| Some(format!("{}: {}", v["in_words"].as_str()?, v["warning"].as_str()?))))
        {
            ui.colored_label(warning_text(ui), tight);
        }
        if let Some(Ok(p)) = plan.filter(|_| !running) {
            let all = p["variants"].as_array().map(Vec::as_slice).unwrap_or_default();
            egui::CollapsingHeader::new("Look at the runs first").id_salt("the runs of the plan").show(ui, |ui| {
                egui::ScrollArea::vertical().max_height(220.0).id_salt("the plan").show(ui, |ui| {
                    egui::Grid::new("study plan").striped(true).num_columns(4).spacing([14.0, 4.0]).show(ui, |ui| {
                        for h in ["Run with", "Cells", "Takes", ""] {
                            ui.strong(h);
                        }
                        ui.end_row();
                        for v in all {
                            ui.label(v["in_words"].as_str().unwrap_or_default());
                            ui.label(v["cells"].as_u64().map_or("–".into(), |n| fluidcraft_api::meshcheck::count(n as usize)));
                            ui.label(v["time"].as_str().unwrap_or("–"));
                            if let Some(why) = v["cannot_run"].as_str() {
                                ui.colored_label(error_text(ui), why);
                            } else if let Some(n) = v["already_run"].as_u64() {
                                ui.label(format!("run {n} has it already"));
                            } else if let Some(tight) = v["warning"].as_str() {
                                ui.colored_label(warning_text(ui), tight);
                            } else if let Some(n) = v["goes_on_from"]["run"].as_u64() {
                                ui.label(format!("goes on from step {} of run {n}", v["goes_on_from"]["step"]));
                            } else if v["is_the_case_as_it_is"] == true {
                                ui.weak("the case as it is");
                            }
                            ui.end_row();
                        }
                    });
                });
            });
        }
        ask
    }

    /// Read the study at hand when it, or the case's runs, moved on.
    fn update_study(&mut self, s: &mut Session) {
        s.find_study();
        let Some(h) = &s.study else {
            self.shown = None;
            return;
        };
        let key = [h.id(), h.progress(|p| p.seq), s.revision()];
        if self.shown.as_ref().is_none_or(|x| x.0 != key) {
            if self.shown.as_ref().is_some_and(|x| x.0[0] != key[0]) {
                (self.goal, self.picked, self.along) = (None, None, 0);
            }
            self.shown = s.study_to_read().map(|p| (key, p));
            self.longer = s.study_longer();
            self.since = s.since_study();
            self.reports = s.reports_since_study();
            self.mesh = None;
        }
    }

    /// How the study stands and what came out.
    fn results(&mut self, ui: &mut egui::Ui, s: &Session) -> Option<Ask> {
        let (_, p) = self.shown.as_ref()?;
        let outcomes = &p.outcomes[..];
        let mut ask = None;
        ui.horizontal(|ui| {
            ui.label(RichText::new(&p.spec.name).strong().size(15.0));
            match p.running() {
                Some(_) => {
                    if ui.button("Stop").on_hover_text("Stop the run that is going, and leave out those that wait. What there is stays, and the study can go on later.").clicked() {
                        ask = Some(Ask::Stop);
                    }
                }
                None => {
                    ui.weak(match p.state.as_str() {
                        "stopped" => format!("stopped, {} of {} runs done", outcomes.iter().filter(|o| o.state != "stopped").count(), p.variants.len()),
                        _ => format!("{} run{}", outcomes.len(), if outcomes.len() == 1 { "" } else { "s" }),
                    });
                }
            }
            if !outcomes.is_empty() {
                if ui.button("Copy").on_hover_text("Copy the table, tab-separated: it pastes into a spreadsheet as rows and columns").clicked() {
                    ui.ctx().copy_text(text(p, outcomes));
                    ask = Some(Ask::Copied(outcomes.len()));
                }
                if ui.button("Write a report…").on_hover_text("The table and a chart of each report on one page that opens in any browser").clicked() {
                    ask = rfd::FileDialog::new().add_filter("HTML", &["html"]).set_file_name("study.html").save_file().map(Ask::Report);
                }
            }
        });
        if let (Some(v), Some(h)) = (p.running(), &s.study) {
            progress(ui, p, v, h);
        }
        let goals = goals(p, outcomes);
        if goals.is_empty() {
            for o in outcomes.iter().filter(|o| o.error.is_some()) {
                ui.colored_label(error_text(ui), format!("{}: {}", words_of(p, &o.id), o.error.as_deref().unwrap_or_default()));
            }
            return ask;
        }
        if !self.since.is_empty() {
            let r = ui.colored_label(warning_text(ui), was_changed(&self.since, p.running().is_some()));
            if self.since.len() > CHANGES {
                r.on_hover_text(self.since.iter().map(Changed::text).collect::<Vec<_>>().join("\n"));
            }
        }
        if let Some(r) = &self.reports {
            let (since, button, tip) = with_the_reports(r, p.variants.len(), "these runs");
            ui.horizontal_wrapped(|ui| {
                ui.label(since);
                if ui.add_enabled(!s.running(), egui::Button::new(button)).on_hover_text(tip).clicked() {
                    ask = Some(Ask::Again);
                }
            });
        }
        let goal = self.goal.clone().filter(|g| goals.contains(g)).unwrap_or_else(|| goals[0].clone());
        let along = axes(&p.spec.parameters, &p.variants);
        let x = along.iter().find(|&&i| i == self.along).or(along.first()).copied();
        ui.horizontal(|ui| {
            egui::ComboBox::from_id_salt("study goal").selected_text(&goal).width(180.0).show_ui(ui, |ui| {
                for g in &goals {
                    if ui.selectable_label(*g == goal, g).clicked() {
                        self.goal = Some(g.clone());
                    }
                }
            });
            if along.len() > 1 {
                ui.label("against");
                egui::ComboBox::from_id_salt("study axis").selected_text(x.map_or("", |i| p.spec.parameters[i].label())).width(180.0).show_ui(ui, |ui| {
                    for &i in &along {
                        ui.selectable_value(&mut self.along, i, p.spec.parameters[i].label());
                    }
                });
            }
        });
        if let Some(l) = lowest_and_highest(p, outcomes, &goal) {
            ui.label(l);
            if let Some(t) = &p.to_pick_one {
                ui.weak(format!("{t}."));
            }
        }
        let unit = p.units.get(&goal).map(String::as_str).unwrap_or_default();
        if let Some(plot) = x.and_then(|x| chart(&p.spec.parameters, &p.variants, outcomes, &goal, unit, x)) {
            // (in a low window the table is to be seen beside it)
            let height = (0.42 * ui.clip_rect().height()).clamp(170.0, 340.0);
            ui.allocate_ui(egui::vec2(ui.available_width(), height), |ui| crate::plotview::draw(ui, "study chart", &plot, None, &[], true));
        }
        ui.add_space(4.0);
        if let Some(id) = rows(ui, p, outcomes, &goals, self.picked.as_deref()) {
            // (a second click puts it back)
            self.picked = Some(id).filter(|i| self.picked.as_ref() != Some(i));
        }
        if outcomes.iter().any(|o| !o.still_changing.is_empty()) {
            ui.colored_label(warning_text(ui), "* This value still changed when the run ended, so it is not final: let the runs go on for longer, or compare with care.");
            if let Some(l) = &self.longer {
                let (which, them) = if l.runs == 1 { ("it".to_string(), "this run") } else { (format!("these {}", l.runs), "these runs") };
                let then = if l.go_on { format!("goes on with {them} from there") } else { format!("makes {them} again") };
                let tip = format!("\"{}\" goes from {} to {} in the case, and the study {then}. It keeps the others.", l.criterion.name, l.was, l.to);
                if ui.add_enabled(!s.running(), egui::Button::new(format!("Run {which} twice as long"))).on_hover_text(tip).clicked() {
                    ask = Some(Ask::Longer(l.clone()));
                }
            }
        }
        match self.picked.as_ref().and_then(|id| outcomes.iter().find(|o| o.id == *id)) {
            Some(o) => {
                // how far a finer mesh may move it, where runs at other fidelities tell
                if let Some(n) = o.run.filter(|n| self.mesh.as_ref().is_none_or(|m| m.0 != *n)) {
                    self.mesh = Some((n, runs::find(s, n).and_then(|r| meshstudy::of_run(s, &r))));
                }
                let mesh = self.mesh.as_ref().filter(|m| Some(m.0) == o.run).and_then(|m| m.1.as_ref());
                ask = details(ui, p, o, mesh).or(ask);
            }
            None => {
                ui.weak("Click a run to look at its flow, or to give the case its set-up.");
            }
        }
        ask
    }
}

/// What the case has now, for the hover of an input.
fn now(i: &Input) -> String {
    let unit = if i.unit.is_empty() { String::new() } else { format!(" {}", i.unit) };
    match &i.now {
        Some(Setting::Number(x)) => format!("The case has {}{unit} now. Click to vary something else.", short(*x)),
        Some(v) => format!("The case has {} now. Click to vary something else.", v.words()),
        None => "Click to vary something else.".into(),
    }
}

/// The menu of inputs: the case's own first, then those of each object in a menu of its own.
/// Returns the one picked.
fn pick(ui: &mut egui::Ui, inputs: &[Input], taken: &[String]) -> Option<String> {
    let mut out = None;
    let mut entry = |ui: &mut egui::Ui, i: &Input, label: String| {
        if ui.add_enabled(!taken.contains(&i.key), egui::Button::new(label)).on_disabled_hover_text("In the study already").clicked() {
            out = Some(i.key.clone());
            ui.close();
        }
    };
    for i in inputs.iter().filter(|i| i.group.is_empty()) {
        entry(ui, i, i.label.clone());
    }
    let mut groups: Vec<&str> = vec![];
    for i in inputs.iter().filter(|i| !i.group.is_empty()) {
        if !groups.contains(&i.group.as_str()) {
            groups.push(&i.group);
        }
    }
    if !groups.is_empty() {
        ui.separator();
    }
    for g in groups {
        ui.menu_button(g, |ui| {
            egui::ScrollArea::vertical().max_height(360.0).show(ui, |ui| {
                for i in inputs.iter().filter(|i| i.group == g) {
                    // the object's name is on the menu already
                    let own = i.label.strip_prefix(g).map(|l| l.trim_start_matches([':', ' ']));
                    entry(ui, i, upper_first(own.filter(|l| !l.is_empty()).unwrap_or(&i.label)));
                }
            });
        });
    }
    out
}

/// The values of input `i`, with what they come to. True when they were changed.
fn values(ui: &mut egui::Ui, n: usize, i: &Input, v: &mut Given) -> bool {
    let mut changed = false;
    match v {
        Given::Typed(t) => {
            ui.horizontal(|ui| {
                let wind = i.key == WIND_FROM;
                let (hint, how) = match wind {
                    true => (
                        "0, 90, 180, 270  or  0..315 step 45",
                        "A list, such as 0, 45, 90 or north, north-east, east, or a range: 0..315 step 45 is one every 45°.",
                    ),
                    false => (
                        "5, 10, 20  or  10..30 step 5",
                        "A list, such as 5, 10, 20, or a range: 10..30 step 5 is 10, 15, 20, 25, 30, and 0..30 / 4 is four values from 0 to 30. A unit may follow the last: 36, 72 km/h.",
                    ),
                };
                let field = ui.add(egui::TextEdit::singleline(t).id_salt(("study values", n)).desired_width(230.0).hint_text(hint));
                changed = field.on_hover_text(how).changed();
                if wind {
                    ui.weak("° clockwise from north");
                } else if !i.unit.is_empty() {
                    ui.weak(&i.unit);
                }
            });
            match read_typed(t, i) {
                Ok(v) => {
                    // as typed there is nothing to add but how many; read otherwise, what was read
                    let read = list(&v);
                    let says = if read == t.trim() || v.len() > 12 { format!("{} value{}", v.len(), if v.len() == 1 { "" } else { "s" }) } else { read };
                    ui.weak(says);
                }
                Err(e) => {
                    ui.colored_label(error_text(ui), e);
                }
            }
        }
        Given::Picked(v) => {
            ui.horizontal(|ui| {
                for c in &i.choices {
                    let mut on = v.contains(c);
                    if ui.checkbox(&mut on, c.words()).changed() {
                        v.retain(|x| x != c);
                        if on {
                            v.push(c.clone());
                        }
                        changed = true;
                    }
                }
            });
            ui.label("");
        }
        Given::Files(v) => {
            ui.vertical(|ui| {
                let mut gone = None;
                for (k, f) in v.iter().enumerate() {
                    ui.horizontal(|ui| {
                        let name = f.file_name().map_or_else(|| f.display().to_string(), |n| n.to_string_lossy().into_owned());
                        ui.label(name).on_hover_text(f.display().to_string());
                        if ui.small_button("×").on_hover_text("Leave this file out").clicked() {
                            gone = Some(k);
                        }
                    });
                }
                if let Some(k) = gone {
                    v.remove(k);
                    changed = true;
                }
                if ui.button("Add files…").on_hover_text("Other versions of this part, each run in its place").clicked() {
                    let dir = v.first().and_then(|f| f.parent()).map(PathBuf::from);
                    let mut d = rfd::FileDialog::new().add_filter("Parts", &["stl", "3mf", "step", "stp"]);
                    if let Some(dir) = dir {
                        d = d.set_directory(dir);
                    }
                    for f in d.pick_files().unwrap_or_default() {
                        if !v.contains(&f) {
                            v.push(f);
                            changed = true;
                        }
                    }
                }
            });
            ui.weak(format!("{} file{}", v.len(), if v.len() == 1 { "" } else { "s" }));
        }
    }
    changed
}

/// "6 runs, about 40 min in all. The case has 2 of them already."
fn takes(p: &Value) -> String {
    let (count, to_run) = (p["count"].as_u64().unwrap_or(0), p["to_run"].as_u64().unwrap_or(0));
    let cannot = p["invalid"].as_u64().unwrap_or(0);
    let had = count.saturating_sub(to_run + cannot);
    let runs = |n: u64| format!("{n} run{}", if n == 1 { "" } else { "s" });
    let time = p["time"].as_str().map(|t| format!(", {t} in all")).unwrap_or_default();
    match (to_run, had) {
        (0, 0) => runs(count),
        (0, _) => format!("The case has {} already, so this takes no time.", if had == 1 { "this run".into() } else { format!("all {had} runs") }),
        (n, 0) => format!("{}{time}.", runs(n)),
        (n, _) => format!("{} to make{time}. The case has {had} of the {count} already.", runs(n)),
    }
}

/// What `study.start` answered, in words.
pub fn started(r: &Value) -> String {
    format!("the study has started. {}", takes(&json!({"count": r["variants"], "to_run": r["to_run"], "time": r["time"]})))
}

/// A study that is running, in a line for the box above the tree: "Study: run 2 of 6, about 12 min
/// left.", "Wind comfort: direction 3 of 12, 40 min left."
pub fn in_a_line(s: &Session) -> Option<String> {
    if let Some(h) = s.study.as_ref().filter(|h| h.running()) {
        let (done, all) = h.progress(|p| (p.outcomes.len(), p.variants.len()));
        let to_go = h.left().map(|l| format!(", {} left", study::time_words(l))).unwrap_or_default();
        return Some(format!("Study: run {} of {all}{to_go}.", (done + 1).min(all)));
    }
    let h = s.wind_comfort.as_ref().filter(|h| h.running())?;
    h.progress(|p| {
        let to_go = p.seconds_left().map(|t| format!(", {} left", fluidcraft::preflight::duration(t))).unwrap_or_default();
        Some(format!("Wind comfort: direction {} of {}{to_go}.", (p.ended.len() + 1).min(p.todo.len()), p.todo.len()))
    })
}

/// How far the study has come.
fn progress(ui: &mut egui::Ui, p: &StudyProgress, v: &Variant, h: &study::StudyHandle) {
    let now = h.run_now();
    // (how far the run that goes has come, by the step it ends at the latest)
    let part = now.map_or(0.0, |n| n.part() as f32);
    let (done, all) = (p.outcomes.len(), p.variants.len());
    ui.horizontal(|ui| {
        ui.add(egui::ProgressBar::new((done as f32 + part) / all.max(1) as f32).desired_width(220.0).text(format!("run {} of {all}", done + 1)));
        let step = now.filter(|n| n.step > 0).map(|n| format!(", step {}", n.step)).unwrap_or_default();
        let to_go = h.left().map(|l| format!(", {} left", study::time_words(l))).unwrap_or_default();
        ui.colored_label(ok_text(ui), format!("{}{step}{to_go}", v.words(&p.spec.parameters)));
    });
    ui.ctx().request_repaint_after(Duration::from_millis(500));
}

fn words_of(p: &StudyProgress, id: &str) -> String {
    p.variants.iter().find(|v| v.id == id).map(|v| v.words(&p.spec.parameters)).unwrap_or_default()
}

/// How many changes the line about them has; all of them are in its hover text.
const CHANGES: usize = 4;

/// The case was changed since the study's runs: how, and what that means for their values.
fn was_changed(changed: &[Changed], running: bool) -> String {
    let next = if running { "The study goes on with the case as it was." } else { "The values are of the case as it was. Run the study for new ones." };
    format!("Changed since these runs: {}. {next}", changes::line(changed, CHANGES))
}

/// What is told of the reports `r`, which came after `runs` ("these runs"), the button that has them taken in, and what that
/// means for the `count` runs there are.
pub fn with_the_reports(r: &ReportsSince, count: usize, runs: &str) -> (String, String, &'static str) {
    let it = if r.added.len() + r.changed.len() == 1 { "it" } else { "them" };
    let why = "What a run saves is the flow it ended with. That gives no mean over the run, and not the value of a flow that swings or goes in time.";
    let said = [("New", &r.added), ("Changed", &r.changed)].into_iter().filter(|x| !x.1.is_empty());
    let since = said.map(|(what, names)| format!("{what} in the case since {runs}: {}.", quoted(names))).collect::<Vec<_>>().join(" ");
    let (button, tip) = match r.runs {
        0 if r.changed.is_empty() => (format!("Add {it} to the table"), "Read from the flow that each run ended with. No run is made again."),
        0 if r.added.is_empty() => (format!("Read {it} again"), "Read from the flow that each run ended with, as the case has it now. No run is made again."),
        0 => ("Put them in the table".into(), "Read from the flow that each run ended with, as the case has them now. No run is made again."),
        1 => (format!("Make 1 run again for {it}"), why),
        n if n >= count => (format!("Make all {count} runs again for {it}"), why),
        n => (format!("Make {n} of the {count} runs again for {it}"), why),
    };
    (since, button, tip)
}

/// The reports that came out, those the case is run for first.
fn goals(p: &StudyProgress, outcomes: &[Outcome]) -> Vec<String> {
    let mut all: Vec<String> = p.first.iter().filter(|g| outcomes.iter().any(|o| o.goals.contains_key(*g))).cloned().collect();
    for g in outcomes.iter().flat_map(|o| o.goals.keys()) {
        if !all.contains(g) {
            all.push(g.clone());
        }
    }
    all
}

/// What the study gave, in a line: "Drag coefficient. Lowest 0.312: Inlet speed 8 m/s. Highest …", and whether some of
/// it is not final. (Another value that still changed has its star in the table.) None without two values to compare.
pub fn found(p: &StudyProgress) -> Option<String> {
    let goal = goals(p, &p.outcomes).into_iter().next()?;
    let both = lowest_and_highest(p, &p.outcomes, &goal)?;
    let not_final = match p.outcomes.iter().filter(|o| o.still_changing.contains(&goal)).count() {
        0 => String::new(),
        1 => " One run had not settled when it ended.".into(),
        n => format!(" {n} runs had not settled when they ended."),
    };
    Some(format!("{goal}. {both}{not_final}"))
}

/// "Lowest 0.312: Inlet speed 8 m/s. Highest 0.345: Inlet speed 12 m/s."
fn lowest_and_highest(p: &StudyProgress, outcomes: &[Outcome], goal: &str) -> Option<String> {
    let env = fluidcraft_report::study::envelope(outcomes, &Default::default());
    let e = env.goals.into_iter().find(|e| e.goal == goal).filter(|e| e.count > 1)?;
    let unit = p.units.get(goal).filter(|u| !u.is_empty()).map(|u| format!(" {u}")).unwrap_or_default();
    let one = |v: f64, id: &str| format!("{}{unit}: {}", number(v), words_of(p, id));
    Some(format!("Lowest {}. Highest {}.", one(e.best_value, &e.best_variant), one(e.worst_value, &e.worst_variant)))
}

/// The runs of the study in a table. Returns the one that was clicked.
fn rows(ui: &mut egui::Ui, p: &StudyProgress, outcomes: &[Outcome], goals: &[String], picked: Option<&str>) -> Option<String> {
    let mut clicked = None;
    let running = p.running().map(|v| v.id.clone());
    egui::ScrollArea::horizontal().id_salt("study results").show(ui, |ui| {
        egui::Grid::new("study results").striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
            for x in &p.spec.parameters {
                ui.strong(heading(&with_unit(x.label(), &x.unit)));
            }
            for g in goals {
                ui.strong(heading(&with_unit(g, p.units.get(g).map(String::as_str).unwrap_or_default())));
            }
            for h in ["At the end", "Run", "Took"] {
                ui.strong(h);
            }
            ui.end_row();
            for v in &p.variants {
                let o = outcomes.iter().find(|o| o.id == v.id);
                let mut first = egui::Rect::NOTHING;
                for x in &v.values {
                    let r = ui.selectable_label(picked == Some(&v.id), x.words());
                    first = first.union(r.rect);
                    if r.clicked() {
                        clicked = Some(v.id.clone());
                    }
                }
                for g in goals {
                    match o.and_then(|o| Some((o.goals.get(g)?, o.still_changing.contains(g)))) {
                        Some((x, true)) => ui.colored_label(warning_text(ui), format!("{}*", number(*x))),
                        Some((x, false)) => ui.monospace(number(*x)),
                        None => ui.weak("–"),
                    };
                }
                stands(ui, o, &p.first, running.as_ref() == Some(&v.id));
                ui.label(o.and_then(|o| o.run).map_or("–".into(), |n| n.to_string()));
                let last = match o {
                    Some(o) if o.from_before => ui.weak("run before").on_hover_text("The case had this run already, so the study did not make it again"),
                    Some(o) => ui.label(o.seconds.map_or("–".into(), fluidcraft::preflight::duration)),
                    None => ui.weak("–"),
                };
                if row_clicked(ui, first, &last) {
                    clicked = Some(v.id.clone());
                }
                ui.end_row();
            }
        });
    });
    clicked
}

/// How a run of the study stands: `first` is what the case is run for, and each of the other values
/// has a mark of its own.
fn stands(ui: &mut egui::Ui, o: Option<&Outcome>, first: &[String], running: bool) {
    match o {
        None if running => ui.colored_label(ok_text(ui), "running"),
        None => ui.weak("waiting"),
        Some(o) => match (&o.error, o.state.as_str()) {
            (Some(e), _) => ui.colored_label(error_text(ui), format!("failed: {}", crate::answer::cause(e))).on_hover_text(e),
            (_, "stopped") => ui.label("stopped"),
            _ if o.still_changing.iter().any(|g| first.is_empty() || first.contains(g)) => {
                ui.colored_label(warning_text(ui), "still changing").on_hover_text(format!("These had not settled: {}", o.still_changing.join(", ")))
            }
            _ => ui.label("settled"),
        },
    };
}

/// What can be done with the run picked, and what other runs say of its mesh.
fn details(ui: &mut egui::Ui, p: &StudyProgress, o: &Outcome, mesh: Option<&MeshStudy>) -> Option<Ask> {
    let mut ask = None;
    ui.horizontal_wrapped(|ui| {
        ui.strong(words_of(p, &o.id));
        let Some(run) = o.run else { return };
        let flow = ui.button("Show its flow").on_hover_text("The scenes show the flow this run ended with, until you close it or run the case again");
        if flow.clicked() {
            ask = Some(Ask::Flow(run));
        }
        if ui.button("Give the case this set-up").on_hover_text("The case gets these values, and this run is one of its own. Undo brings back what you have.").clicked() {
            ask = Some(Ask::SetUp(run));
        }
        if let Some(d) = &o.folder {
            if ui.button("Open its folder").on_hover_text(d.display().to_string()).clicked() {
                ask = Some(Ask::Folder(d.clone()));
            }
        }
    });
    if let Some(m) = mesh {
        ui.label(&m.in_words).on_hover_text(crate::answer::how_far(m));
    }
    ask
}

fn with_unit(name: &str, unit: &str) -> String {
    if unit.is_empty() {
        name.to_string()
    } else {
        format!("{name} [{unit}]")
    }
}

fn upper_first(t: &str) -> String {
    let mut c = t.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// The table for a spreadsheet: the numbers in full, a column each.
fn text(p: &StudyProgress, outcomes: &[Outcome]) -> String {
    let goals = goals(p, outcomes);
    let mut head: Vec<String> = p.spec.parameters.iter().map(|x| with_unit(x.label(), &x.unit)).collect();
    head.extend(goals.iter().map(|g| with_unit(g, p.units.get(g).map(String::as_str).unwrap_or_default())));
    head.extend(["State", "Still changing", "Run", "Seconds", "Folder"].map(String::from));
    let mut out = head.join("\t") + "\n";
    for v in &p.variants {
        let Some(o) = outcomes.iter().find(|o| o.id == v.id) else { continue };
        let mut cells: Vec<String> = v.values.iter().map(|x| x.number().map_or_else(|| x.words(), |n| n.to_string())).collect();
        cells.extend(goals.iter().map(|g| o.goals.get(g).map(|x| x.to_string()).unwrap_or_default()));
        cells.push(o.state.clone());
        cells.push(o.still_changing.join("; "));
        cells.push(o.run.map(|n| n.to_string()).unwrap_or_default());
        cells.push(o.seconds.map(|t| t.to_string()).unwrap_or_default());
        cells.push(o.folder.as_ref().map(|d| d.display().to_string()).unwrap_or_default());
        out += &cells.iter().map(|c| c.replace(['\t', '\n'], " ")).collect::<Vec<_>>().join("\t");
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_long_heading_takes_two_lines() {
        assert_eq!(heading("Highest temperature of heatsink [°C]"), "Highest temperature\nof heatsink [°C]");
        assert_eq!(heading("Changed since the run before"), "Changed since\nthe run before");
        assert_eq!(heading("Drag coefficient"), "Drag coefficient");
        assert_eq!(heading("Mitteltemperaturverteilung"), "Mitteltemperaturverteilung");
    }

    #[test]
    fn what_reports_that_were_added_or_changed_since_take() {
        let told = |added: &[&str], changed: &[&str], runs: usize| {
            let names = |list: &[&str]| list.iter().map(|r| r.to_string()).collect();
            let (since, button, tip) = with_the_reports(&ReportsSince { added: names(added), changed: names(changed), runs }, 5, "these runs");
            format!("{since} [{button}] {tip}")
        };
        let read = "Read from the flow that each run ended with";
        assert_eq!(told(&["Side force"], &[], 0), format!("New in the case since these runs: \"Side force\". [Add it to the table] {read}. No run is made again."));
        assert_eq!(told(&[], &["Gauge"], 0), format!("Changed in the case since these runs: \"Gauge\". [Read it again] {read}, as the case has it now. No run is made again."));
        assert!(told(&["Loss"], &["Gauge"], 0).ends_with(&format!(" [Put them in the table] {read}, as the case has them now. No run is made again.")));
        let both = told(&["Side force", "Lift force", "Loss"], &["Gauge"], 1);
        let since = "New in the case since these runs: \"Side force\", \"Lift force\" and \"Loss\". Changed in the case since these runs: \"Gauge\".";
        assert!(both.starts_with(&format!("{since} [Make 1 run again for them] What a run saves is the flow it ended with.")), "{both}");
        assert!(told(&["Loss"], &[], 2).contains("[Make 2 of the 5 runs again for it]"));
        assert!(told(&["Loss"], &[], 5).contains("[Make all 5 runs again for it]"));
    }

    #[test]
    fn a_case_that_was_changed_since_says_so() {
        let turned = [Changed { what: "Part \"Wing\" turned about Y".into(), from: Some("0°".into()), to: Some("5°".into()), ..Changed::default() }];
        assert_eq!(
            was_changed(&turned, false),
            "Changed since these runs: Part \"Wing\" turned about Y 0° → 5°. The values are of the case as it was. Run the study for new ones."
        );
        assert!(was_changed(&turned, true).ends_with("The study goes on with the case as it was."));
    }

    fn numbers(text: &str, unit: &str) -> Vec<f64> {
        read_values(text, unit).unwrap_or_else(|e| panic!("{text}: {e}")).iter().map(|v| v.number().unwrap()).collect()
    }

    /// A list as people write one, with a point or a comma in its numbers.
    #[test]
    fn the_values_typed() {
        for (text, want) in [
            ("5, 10, 20", &[5.0, 10.0, 20.0][..]),
            ("5,10,20", &[5.0, 10.0, 20.0]),
            ("5 10 20", &[5.0, 10.0, 20.0]),
            ("5; 10;20", &[5.0, 10.0, 20.0]),
            ("0,5 1,5", &[0.5, 1.5]),
            ("0,5, 1,5, 2", &[0.5, 1.5, 2.0]),
            ("0,5; 1", &[0.5, 1.0]),
            ("-5, 0, 5", &[-5.0, 0.0, 5.0]),
            ("1e-5, 2e-5", &[1e-5, 2e-5]),
            ("10..30 step 5", &[10.0, 15.0, 20.0, 25.0, 30.0]),
            ("0,5..2 step 0,5", &[0.5, 1.0, 1.5, 2.0]),
            ("0.1..0.3 step 0.1", &[0.1, 0.2, 0.3]),
            ("30..10 Step 10", &[30.0, 20.0, 10.0]),
            ("0..10 step 4", &[0.0, 4.0, 8.0]),
            ("-5..5 step 5", &[-5.0, 0.0, 5.0]),
            ("10..30 / 5", &[10.0, 15.0, 20.0, 25.0, 30.0]),
            ("0,1..0,3/3", &[0.1, 0.2, 0.3]),
            ("5, 10,", &[5.0, 10.0]),
        ] {
            assert_eq!(numbers(text, "m/s"), want, "{text}");
        }
        assert_eq!(numbers("36, 72 km/h", "m/s"), [10.0, 20.0], "the unit goes for both");
        assert_eq!(numbers("36 km/h 20 m/s", "m/s"), [10.0, 20.0]);
        assert_eq!(numbers("36..72 km/h / 3", "m/s"), [10.0, 15.0, 20.0]);
        assert_eq!(numbers("36..72 km/h step 18", "m/s"), [10.0, 15.0, 20.0]);
        assert_eq!(numbers("36..72 step 18 km/h", "m/s"), [10.0, 15.0, 20.0]);
        assert_eq!(numbers("20..40 °C step 10", "K"), [293.15, 303.15, 313.15], "a step of 10 °C is one of 10 K");
        assert!(read_values("1..2 m step 50 cm", "m").unwrap_err().contains("one unit"));
        assert_eq!(numbers("5 deg, 10°", "°"), [5.0, 10.0]);
        // a design's own parameter has a unit of its own
        assert_eq!(read_values("40, 60 mm", "").unwrap(), [Setting::from("40 mm"), "60 mm".into()]);
        assert!(read_values("", "").unwrap_err().contains("such as"));
        assert!(read_values("ten", "").is_err());
        for text in ["10..30", "10..30 step", "10..30 step 0", "10..30 / 0"] {
            assert_eq!(read_values(text, "m/s").unwrap_err(), "say how far apart the values are: 10..30 step 5", "{text}");
        }
        // a step typed as the number of values is told what it is, with what was meant
        assert!(read_values("0.5..3 / 0.5", "m/s").unwrap_err().ends_with("For one every 0.5: 0.5..3 step 0.5"));
        assert!(read_values("0..1 step 1e-9", "m/s").unwrap_err().contains("too many"));
        assert!(read_values("5 kg", "m/s").unwrap_err().contains("mass"));

        // the wind goes by its name too
        let wind = Input { key: WIND_FROM.into(), label: "Wind from".into(), unit: "°".into(), group: String::new(), now: None, start: vec![], choices: vec![] };
        let from = |text: &str| read_typed(text, &wind).map(|v| v.iter().map(|v| v.number().unwrap()).collect::<Vec<_>>());
        assert_eq!(from("north, South-West, 300").unwrap(), [0.0, 225.0, 300.0]);
        assert_eq!(from("0..315 step 45").unwrap(), [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0]);
        assert_eq!(from("0..315 / 8"), from("0..315 step 45"));
        assert!(from("somewhere").is_err());
    }

    /// The tab starts with what most studies vary, around what the case has; an input asked for
    /// from elsewhere takes its place, but not that of a row somebody has changed.
    #[test]
    fn the_first_row_is_around_the_case() {
        let mut s = Session::default();
        execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 30.0}})).unwrap();
        execute(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
        let keys = |t: &StudyTab| -> Vec<String> { t.rows.iter().map(|r| r.key.clone()).collect() };
        let mut t = StudyTab::default();
        t.update_inputs(&mut s);
        assert_eq!(t.rows, [Row { key: "speed".into(), values: Given::Typed("24, 30, 36".into()) }]);
        // it follows the case until it is touched
        execute(&mut s, "case.set", json!({"speed": 10.0})).unwrap();
        t.update_inputs(&mut s);
        assert_eq!(t.rows[0].values, Given::Typed("8, 10, 12".into()));
        t.add_input(&mut s, "Ball/radius");
        assert_eq!(t.rows, [Row { key: "Ball/radius".into(), values: Given::Typed("0.4, 0.5, 0.6".into()) }]);
        t.add_input(&mut s, "fidelity");
        assert_eq!(keys(&t), ["Ball/radius", "fidelity"]);
        assert_eq!(t.params().unwrap()["parameters"][1]["values"], json!(["Draft", "Standard", "Final"]));
        // the part is gone, and with it what was varied of it
        execute(&mut s, "parts.delete", json!({"name": "Ball"})).unwrap();
        t.update_inputs(&mut s);
        assert_eq!(keys(&t), ["fidelity"]);
    }

    /// The values are in the units you prefer, and those typed follow when you pick others. What the
    /// case has is the case, however few of its digits the line shows.
    #[test]
    fn the_values_are_in_the_units_you_prefer() {
        use fluidcraft_case::units::{preferring, Preferred};
        let mut s = Session::default();
        execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 30.0}})).unwrap();
        execute(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
        let mut t = StudyTab::default();
        for key in ["speed", "Ball/radius", "Ball/rotate.y"] {
            t.add_input(&mut s, key);
        }
        let typed = |t: &StudyTab| -> Vec<String> { t.rows.iter().map(|r| if let Given::Typed(t) = &r.values { t.clone() } else { panic!("{r:?}") }).collect() };
        let si = ["24, 30, 36", "0.4, 0.5, 0.6", "-5, 0, 5"];
        assert_eq!(typed(&t), si);
        for (preset, want) in [
            ("SI (mm, km/h, °C, kN)", ["86.4, 108, 129.6", "400, 500, 600", "-5, 0, 5"]),
            ("US (ft, kn, °F, lbf, psi)", ["46.65227, 58.31533, 69.9784", "1.312336, 1.64042, 1.968504", "-5, 0, 5"]),
            ("SI", si),
        ] {
            preferring(Preferred::preset(preset).unwrap(), || {
                t.inputs_at = None;
                t.update_inputs(&mut s);
                assert_eq!(typed(&t), want, "{preset}");
                let plan = execute(&mut s, "study.plan", t.params().unwrap()).unwrap().json;
                let same: Vec<usize> = (0..27).filter(|n| plan["variants"][n]["is_the_case_as_it_is"] == true).collect();
                assert_eq!((plan["count"].as_u64(), same), (Some(27), vec![13]), "{preset}: the middle of each");
            });
        }
    }

    /// A temperature is typed and read in °C, as in its own box, and is one of the case's in K.
    #[test]
    fn a_temperature_is_varied_in_degrees() {
        let mut s = Session::default();
        execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 30.0}})).unwrap();
        let physics = s.case.setup.physics.get(0).unwrap().name.clone();
        execute(&mut s, "energy.set", json!({"physics": physics, "energy": {"initial_temperature": 293.15}})).unwrap();
        let key = format!("physics/{physics}/energy.initial_temperature");
        let mut t = StudyTab::default();
        t.add_input(&mut s, &key);
        assert_eq!(t.rows[0].values, Given::Typed("10, 20, 30".into()));
        let row = t.inputs.iter().find(|i| i.key == key).unwrap();
        assert_eq!((row.label.as_str(), row.unit.as_str()), (format!("{physics}: starting temperature").as_str(), "°C"));
        t.rows[0].values = Given::Typed("20, 35".into());
        let plan = execute(&mut s, "study.plan", t.params().unwrap()).unwrap().json;
        let v = &plan["variants"];
        assert_eq!((&v[0]["is_the_case_as_it_is"], &v[1]["settings"][key.as_str()]), (&json!(true), &json!(308.15)), "{v}");
        assert_eq!(v[1]["in_words"], json!(format!("{physics}: starting temperature 35 °C")), "{v}");
    }

    #[test]
    fn what_a_study_found_is_told_with_the_runs_whose_answer_is_not_final() {
        let run = |id: &str, drag: f64, still_changing: &[&str]| Outcome {
            id: id.into(),
            goals: [("Drag force".to_string(), drag), ("Strongest suction".to_string(), -110.9)].into(),
            still_changing: still_changing.iter().map(|g| g.to_string()).collect(),
            ..Default::default()
        };
        let study = |still_changing: &[&str]| StudyProgress {
            outcomes: vec![run("V01", 1695.0, still_changing), run("V02", 3386.0, &["Strongest suction"])],
            first: vec!["Drag force".into()],
            ..Default::default()
        };
        // the suction at one corner still moves, the drag that it tells of does not
        let settled = found(&study(&[])).unwrap();
        assert!(settled.starts_with("Drag force. Lowest 1695") && !settled.contains("settled"), "{settled}");
        assert!(found(&study(&["Drag force"])).unwrap().ends_with(" One run had not settled when it ended."));
    }

    #[test]
    fn what_a_study_takes_in_words() {
        let p = |count: u64, to_run: u64, invalid: u64| takes(&json!({"count": count, "to_run": to_run, "invalid": invalid, "time": "about 12 min"}));
        assert_eq!(p(3, 3, 0), "3 runs, about 12 min in all.");
        assert_eq!(p(3, 1, 0), "1 run to make, about 12 min in all. The case has 2 of the 3 already.");
        assert_eq!(p(3, 0, 0), "The case has all 3 runs already, so this takes no time.");
        assert_eq!(p(3, 2, 1), "2 runs, about 12 min in all.");
        let r = json!({"variants": 3, "to_run": 2, "time": "about 12 min"});
        assert_eq!(started(&r), "the study has started. 2 runs to make, about 12 min in all. The case has 1 of the 3 already.");
    }
}
