// SPDX-License-Identifier: AGPL-3.0-or-later
//! The New case dialog (File > New case…, Ctrl+N): a card for each case template that
//! `template.list` offers, and one for an empty case. The picked template's inputs are a small
//! form with units and defaults; Create runs `template.apply` (or `case.new`) through the command
//! layer, as an agent would.

use crate::importdialog::Row;
use crate::setupprops::{parse_in, show_in};
use eframe::egui::{self, RichText};
use fluidcraft::parts::{file_has_unit, LengthUnit};
use fluidcraft_case::units::{self, parse_unit, range, Dim, In};
use serde_json::{json, Value};
use std::path::Path;

/// A case template as a form.
#[derive(Clone, Debug)]
pub struct Form {
    pub id: String,
    pub title: String,
    /// What it is for, in one line.
    pub purpose: String,
    pub inputs: Vec<Input>,
}

/// One input of a template.
#[derive(Clone, Debug)]
pub struct Input {
    pub name: String,
    pub label: String,
    /// `file`, `number`, `vector`, `choice`, `bool` or `text`.
    pub kind: String,
    /// The template's unit for it.
    pub own_unit: String,
    /// The unit it is shown and typed in: the one you prefer for its kind, else its own.
    pub unit: String,
    /// In SI units.
    pub default: Value,
    pub required: bool,
    pub help: String,
    /// (label, value) of a choice.
    pub choices: Vec<(String, Value)>,
    /// What leaving it empty means, when it may be left empty.
    pub empty: Option<String>,
    /// The file types a `file` may be, by extension.
    pub files: Vec<String>,
    /// The largest size of an STL file that a guess takes to be in metres, when the template has one
    /// of its own (a building is larger than most parts).
    pub metres_up_to: Option<f64>,
    /// The inputs that a number in its box may be for instead, by the unit typed with it: (name, the
    /// template's unit). A pipe's flow where its speed goes.
    pub or: Vec<(String, String)>,
    /// What says so beside the box.
    pub or_words: String,
}

impl Input {
    /// Ask for the file, among those the input takes.
    fn browse(&self) -> Option<std::path::PathBuf> {
        // (file names are told apart by case on Linux)
        let ext: Vec<String> = self.files.iter().flat_map(|e| [e.to_lowercase(), e.to_uppercase()]).collect();
        let takes = |e: &str| self.files.iter().any(|f| f == e);
        let named = match self.files.len() {
            _ if takes("csv") => "Hours of wind",
            _ if takes("geojson") => "Maps, STL, 3MF or STEP files",
            0 | 1 => "STL files",
            _ => "STL, 3MF or STEP files",
        };
        rfd::FileDialog::new().add_filter(named, &ext).pick_file()
    }
}

/// The forms in a `template.list` result.
pub fn forms(list: &Value) -> Vec<Form> {
    let s = |v: &Value| v.as_str().unwrap_or("").to_string();
    list["templates"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|t| Form {
            id: s(&t["template"]),
            title: s(&t["title"]),
            purpose: s(&t["purpose"]),
            inputs: t["inputs"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|i| Input {
                    name: s(&i["name"]),
                    label: s(&i["label"]),
                    kind: s(&i["kind"]),
                    own_unit: s(&i["unit"]),
                    unit: s(&i["unit"]),
                    default: i["default"].clone(),
                    required: i["required"] == true,
                    help: s(&i["help"]),
                    choices: i["choices"].as_array().into_iter().flatten().map(|c| (s(&c["label"]), c["value"].clone())).collect(),
                    empty: i["empty"].as_str().map(str::to_string),
                    files: i["files"].as_array().into_iter().flatten().map(s).collect(),
                    metres_up_to: i["metres_up_to"].as_f64(),
                    or: i["or"].as_array().into_iter().flatten().map(|o| (s(&o["name"]), s(&o["unit"]))).collect(),
                    or_words: s(&i["or_words"]),
                })
                .collect(),
        })
        .collect()
}

/// The forms the New case dialog and the start page offer. The free-fall lifeboat template is
/// left out (the start page has examples instead); it is still there for `template.apply`, an
/// agent and a case file made from it.
pub fn offered(forms: Vec<Form>) -> Vec<Form> {
    forms.into_iter().filter(|f| f.id != "free_fall_lifeboat").collect()
}

/// What the empty case is, on its card.
pub const EMPTY: &str = "The default wind tunnel with nothing in it: import a part and go.";

/// What is typed or picked for one input.
#[derive(Clone, Debug, PartialEq)]
enum Entry {
    Text(String),
    Three([String; 3]),
    Choice(usize),
    Yes(bool),
}

fn unit_dim(unit: &str) -> Dim {
    parse_unit(unit).map(|u| u.1).unwrap_or(Dim::NONE)
}

/// The entry an input starts with: its default, in its unit.
fn entry(i: &Input) -> Entry {
    match i.kind.as_str() {
        "vector" => {
            let d = i.default.as_array().cloned().unwrap_or_default();
            Entry::Three([0, 1, 2].map(|k| d.get(k).and_then(Value::as_f64).map(|v| show_in(v, &i.unit)).unwrap_or_default()))
        }
        "choice" => Entry::Choice(i.choices.iter().position(|c| c.1 == i.default).unwrap_or(0)),
        "bool" => Entry::Yes(i.default.as_bool().unwrap_or(false)),
        "number" => Entry::Text(i.default.as_f64().map(|v| show_in(v, &i.unit)).unwrap_or_default()),
        _ => Entry::Text(i.default.as_str().unwrap_or("").to_string()),
    }
}

/// The number typed in the box of `i`, in SI units, and the input it is for: `i` itself, or the one of [`Input::or`] whose
/// unit it has.
fn number<'a>(i: &'a Input, typed: &str) -> Result<(&'a str, f64), String> {
    parse_in(typed, &i.unit, unit_dim(&i.unit)).map(|v| (i.name.as_str(), v)).or_else(|e| {
        let of = |(name, unit): &'a (String, String)| parse_in(typed, unit, unit_dim(unit)).ok().map(|v| (name.as_str(), v));
        i.or.iter().find_map(of).ok_or(e)
    })
}

/// The template's inputs as `template.apply` takes them (values in SI units), or what is
/// missing or wrong.
fn inputs(form: &Form, entries: &[Entry]) -> Result<Value, String> {
    let mut j = json!({ "template": form.id });
    for (i, e) in form.inputs.iter().zip(entries) {
        let dim = unit_dim(&i.unit);
        let mut name = i.name.as_str();
        let v = match e {
            // (a number left as it came is the default itself, not the digits that are shown)
            Entry::Text(_) | Entry::Three(_) if ["number", "vector"].contains(&i.kind.as_str()) && !i.default.is_null() && *e == entry(i) => i.default.clone(),
            Entry::Text(t) if t.trim().is_empty() => {
                if i.required {
                    return Err(format!("{}: {}", i.label, if i.kind == "file" { "pick the file" } else { "give a value" }));
                }
                continue;
            }
            Entry::Text(t) => match i.kind.as_str() {
                "number" => {
                    let (of, v) = number(i, t).map_err(|e| format!("{}: {e}", i.label))?;
                    name = of;
                    json!(v)
                }
                "file" => {
                    let p = Path::new(t.trim());
                    if !p.is_file() {
                        return Err(format!("{}: there is no file {}", i.label, p.display()));
                    }
                    json!(p)
                }
                _ => json!(t.trim()),
            },
            Entry::Three(v) => {
                let mut a = [0.0; 3];
                for k in 0..3 {
                    a[k] = parse_in(&v[k], &i.unit, dim).map_err(|e| format!("{}: {e}", i.label))?;
                }
                json!(a)
            }
            Entry::Choice(k) => i.choices.get(*k).map(|c| c.1.clone()).unwrap_or(Value::Null),
            Entry::Yes(b) => json!(b),
        };
        // a choice of "nothing" (units guessed from the part's size) is left out
        if !v.is_null() {
            j[name] = v;
        }
    }
    Ok(j)
}

/// What the dialog asks to make.
#[derive(Clone, Debug, PartialEq)]
pub enum Create {
    /// `case.new`.
    Empty,
    /// `template.apply` with these inputs.
    Template(Value),
}

/// A card to pick: title in bold and what it is for. Click it to pick it. The cards drawn in one
/// row (one parent `ui`) all get the height of the tallest, so the row reads as a set.
pub fn card(ui: &mut egui::Ui, title: &str, purpose: &str, selected: bool, width: f32) -> egui::Response {
    // its size is known only once it is drawn: too late for the row to wrap by itself
    crate::app::keep_together(ui, width + 22.0);
    let row = ui.scope_id().with("card height");
    let tallest = ui.data(|d| d.get_temp::<f32>(row)).unwrap_or(58.0);
    let v = ui.visuals();
    let (fill, stroke) = if selected { (v.selection.bg_fill.gamma_multiply(0.25), v.selection.stroke) } else { (v.faint_bg_color, v.widgets.noninteractive.bg_stroke) };
    let shown = egui::Frame::new().fill(fill).stroke(stroke).corner_radius(6.0).inner_margin(10.0).show(ui, |ui| {
        // A card sits in a wrapping row, so lay its own contents out top to bottom.
        ui.vertical(|ui| {
            ui.set_width(width);
            ui.set_min_height(tallest);
            let top = ui.min_rect().top();
            ui.label(RichText::new(title).strong().size(15.0));
            ui.add_space(2.0);
            ui.label(RichText::new(purpose).weak()).rect.bottom() - top
        })
        .inner
    });
    if shown.inner > tallest + 0.5 {
        ui.data_mut(|d| d.insert_temp(row, shown.inner));
        ui.ctx().request_repaint();
    }
    let r = shown.response.interact(egui::Sense::click());
    if r.hovered() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
    }
    r
}

/// What is known of the part file named in a form.
enum Named {
    Part(Row),
    /// The buildings of a map file in words, or why they cannot be read.
    Map(Result<String, String>),
}

/// The buildings of the map `file`, as an import takes them: how many, how much ground they cover and how tall.
fn of_map(file: &Path) -> Result<String, String> {
    let r = fluidcraft::buildings::read(file, &Default::default())?.report;
    let [w, d] = [0, 1].map(|a| r.max_m[a] - r.min_m[a]);
    let n = if r.buildings == 1 { "1 building".to_string() } else { format!("{} buildings", r.buildings) };
    Ok(format!("{n} on {}, the tallest {:.0}", range(w, "×", d, "m", |x| format!("{x:.0}")), In(r.tallest_m, "m")))
}

/// The New case dialog.
#[derive(Default)]
pub struct NewCaseDialog {
    pub open: bool,
    pub forms: Vec<Form>,
    /// The picked template (index in `forms`); `None` is the empty case.
    pick: Option<usize>,
    entries: Vec<Entry>,
    /// The part file named in the form, by its text there, read for its size.
    part: Option<(String, Named)>,
    error: Option<String>,
}

impl NewCaseDialog {
    pub fn new(forms: Vec<Form>) -> NewCaseDialog {
        NewCaseDialog { forms, ..Default::default() }
    }

    /// Open the dialog with template `pick` picked (`None`: the empty case), its inputs at their
    /// defaults.
    pub fn open_at(&mut self, pick: Option<usize>) {
        (self.open, self.pick) = (true, None);
        self.select(pick.filter(|&k| k < self.forms.len()));
    }

    /// Pick template `pick`, its inputs at their defaults. A part file already named goes with it.
    fn select(&mut self, pick: Option<usize>) {
        let is_part = |i: &Input| i.kind == "file" && i.name == "part";
        let named = self.pick.and_then(|k| self.forms[k].inputs.iter().zip(&self.entries).find(|(i, _)| is_part(i)).map(|(_, e)| e.clone()));
        // (you may prefer other units than when the dialog was open last)
        for i in self.forms.iter_mut().flat_map(|f| &mut f.inputs) {
            i.unit = units::shown_in(&i.own_unit).to_string();
        }
        self.pick = pick;
        self.entries = pick.map(|k| self.forms[k].inputs.iter().map(|i| named.clone().filter(|_| is_part(i)).unwrap_or_else(|| entry(i))).collect()).unwrap_or_default();
        self.part = None;
        self.error = None;
    }

    /// Read the part file named in the form of template `k`, once for each file named.
    fn read_part(&mut self, k: usize) {
        let named = self.forms[k].inputs.iter().zip(&self.entries).find_map(|(i, e)| match e {
            Entry::Text(t) if i.kind == "file" => Some(t.trim().to_string()),
            _ => None,
        });
        let Some(t) = named.filter(|t| Path::new(t).is_file()) else {
            self.part = None;
            return;
        };
        if self.part.as_ref().is_none_or(|(read, _)| *read != t) {
            let takes_maps = self.forms[k].inputs.iter().any(|i| i.files.iter().any(|f| f == "geojson"));
            let read = if takes_maps && fluidcraft::buildings::is_map(Path::new(&t)) {
                Named::Map(of_map(Path::new(&t)))
            } else {
                let mut row = Row::new(t.clone().into());
                if let Some(metres) = self.forms[k].inputs.iter().find_map(|i| i.metres_up_to) {
                    row.guess_beyond(metres);
                }
                Named::Part(row)
            };
            self.part = Some((t, read));
            self.error = None;
        }
    }

    /// The part's size with the unit `picked` (a scale; none: the guess), or why it cannot be read.
    fn part_size(&self, picked: Option<f64>) -> Option<Result<String, String>> {
        let row = match &self.part.as_ref()?.1 {
            Named::Part(row) => row,
            Named::Map(r) => return Some(r.clone()),
        };
        Some(match &row.read {
            Err(e) => Err(e.clone()),
            Ok(_) => {
                let unit = picked.and_then(LengthUnit::of_metres).filter(|_| row.unit.is_some());
                let size = row.size_in(unit.or(row.unit));
                Ok(match row.unit.filter(|_| unit.is_none()) {
                    Some(guess) => format!("{size}, if the file is in {}", guess.label()),
                    None => size,
                })
            }
        })
    }

    /// What Create makes now, or what is missing.
    fn create(&self) -> Result<Create, String> {
        match self.pick {
            None => Ok(Create::Empty),
            Some(k) => match &self.part {
                Some((_, Named::Part(Row { read: Err(e), .. }) | Named::Map(Err(e)))) => Err(e.clone()),
                _ => inputs(&self.forms[k], &self.entries).map(Create::Template),
            },
        }
    }

    /// Draw the dialog when it is open; returns the case to make once Create is pressed.
    pub fn show(&mut self, ctx: &egui::Context) -> Option<Create> {
        if !self.open {
            return None;
        }
        let mut made = None;
        let mut cancel = false;
        let mut enter = false;
        let m = crate::modal::new(ctx, "new case dialog").show(ctx, |ui| {
            ui.set_width(660.0);
            ui.label(RichText::new("New case").size(20.0).strong());
            ui.weak("A template makes the geometry, physics, regions, bodies and meshes for that kind of case, with values you can change later.");
            ui.add_space(8.0);
            let mut pick = None;
            crate::app::cards(ui, |ui| {
                for (k, f) in self.forms.iter().enumerate() {
                    if card(ui, &f.title, &f.purpose, self.pick == Some(k), 190.0).clicked() {
                        pick = Some(Some(k));
                    }
                }
                if card(ui, "Empty case", EMPTY, self.pick.is_none(), 190.0).clicked() {
                    pick = Some(None);
                }
            });
            if let Some(p) = pick.filter(|p| *p != self.pick) {
                self.select(p);
            }
            ui.add_space(4.0);
            ui.weak("Ships, free surface, compressible flow and more: open a reference case from the examples folder. Step-by-step lessons are under Help > Tutorials.");
            ui.add_space(8.0);
            ui.separator();
            match self.pick {
                None => {
                    ui.label("An empty case needs nothing more; Create makes it.");
                }
                Some(k) => enter = self.form(ui, k),
            }
            if let Some(e) = &self.error {
                ui.add_space(4.0);
                ui.colored_label(crate::preflight::ERR, e);
            }
            ui.add_space(6.0);
            ui.separator();
            ui.horizontal(|ui| {
                if ui.button(RichText::new("  Create  ").strong()).clicked() || enter {
                    match self.create() {
                        Ok(c) => made = Some(c),
                        Err(e) => self.error = Some(e),
                    }
                }
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
            });
        });
        if made.is_some() || cancel || m.should_close() {
            self.open = false;
        }
        made
    }

    /// The inputs of template `k`; true when Enter was pressed in one of its fields, which is as
    /// good as Create.
    fn form(&mut self, ui: &mut egui::Ui, k: usize) -> bool {
        let mut enter = false;
        self.read_part(k);
        let form = self.forms[k].clone();
        // the unit picked for the file; one that carries its own has nothing to pick
        let scale = form.inputs.iter().zip(&self.entries).find_map(|(i, e)| match e {
            Entry::Choice(c) if i.name == "scale" => i.choices.get(*c).and_then(|c| c.1.as_f64()),
            _ => None,
        });
        let carries_unit = self.part.as_ref().and_then(|(t, p)| match p {
            Named::Map(_) => Some("metres (a map says where everything is)"),
            Named::Part(_) => file_has_unit(Path::new(t)).then_some("the file's own (a 3MF or STEP file carries its unit)"),
        });
        let size = self.part_size(scale);
        ui.label(RichText::new(&form.title).strong());
        ui.add_space(2.0);
        egui::Grid::new(("new case form", &form.id)).num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            for (i, e) in form.inputs.iter().zip(self.entries.iter_mut()) {
                let l = crate::app::field(ui, &i.label);
                if !i.help.is_empty() {
                    l.on_hover_text(&i.help);
                }
                ui.horizontal(|ui| match e {
                    Entry::Text(t) => {
                        let hint = i.empty.clone().unwrap_or_default();
                        // Wide enough for a path, or for the hint saying what an empty box means.
                        let w = if i.kind == "file" {
                            330.0
                        } else if hint.is_empty() {
                            120.0
                        } else {
                            170.0
                        };
                        let r = ui.add(egui::TextEdit::singleline(t).desired_width(w).hint_text(hint));
                        enter |= entered(ui, &r);
                        if i.kind == "file" && ui.button("Browse…").clicked() {
                            if let Some(p) = i.browse() {
                                *t = p.display().to_string();
                            }
                        }
                        let bad = i.kind == "number" && !t.trim().is_empty() && number(i, t).is_err();
                        if bad {
                            let or = if i.or_words.is_empty() { String::new() } else { format!(", {}", i.or_words) };
                            ui.colored_label(crate::preflight::ERR, "?").on_hover_text(format!("type a number in {}{or}", i.unit));
                        }
                        ui.weak(&i.unit);
                        if !i.or_words.is_empty() {
                            ui.weak(&i.or_words);
                        }
                    }
                    Entry::Three(v) => {
                        ui.spacing_mut().item_spacing.x = 3.0;
                        for x in v.iter_mut() {
                            let r = ui.add(egui::TextEdit::singleline(x).desired_width(64.0));
                            enter |= entered(ui, &r);
                        }
                        ui.weak(&i.unit);
                    }
                    Entry::Choice(_) if i.name == "scale" && carries_unit.is_some() => {
                        ui.weak(carries_unit.unwrap_or_default());
                    }
                    Entry::Choice(c) => {
                        let shown = i.choices.get(*c).map(|x| x.0.clone()).unwrap_or_default();
                        egui::ComboBox::from_id_salt(("new case choice", &form.id, &i.name)).selected_text(shown).width(200.0).show_ui(ui, |ui| {
                            for (n, (label, _)) in i.choices.iter().enumerate() {
                                ui.selectable_value(c, n, label);
                            }
                        });
                    }
                    Entry::Yes(b) => {
                        ui.checkbox(b, "");
                    }
                });
                ui.end_row();
                // how large that makes the part: a wrong unit shows here, before the case is made
                // (the row is there from the start, or Create would move when the file is read)
                if i.name == "scale" {
                    ui.label("Size");
                    match &size {
                        None => ui.weak("shown when you have chosen a part"),
                        Some(Ok(s)) => ui.label(s),
                        Some(Err(e)) => ui.add(egui::Label::new(RichText::new(e).color(crate::preflight::error_text(ui))).wrap()),
                    };
                    ui.end_row();
                }
            }
        });
        enter
    }
}

/// Whether Enter was pressed in the field `r`.
fn entered(ui: &egui::Ui, r: &egui::Response) -> bool {
    r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setuptree::{first_input, is_setup_case};
    use crate::tree::NodeId;

    fn list() -> Vec<Form> {
        let mut s = fluidcraft_api::Session::default();
        forms(&fluidcraft_api::execute(&mut s, "template.list", json!({})).unwrap().json)
    }

    /// A small closed box, as an STL file, for the templates' part inputs.
    fn box_stl(dir: &Path) -> std::path::PathBuf {
        stl(dir, "box", [8.0, 2.0, 2.0])
    }

    /// A closed box of `size`, as `<name>.stl` in `dir`.
    fn stl(dir: &Path, name: &str, size: [f64; 3]) -> std::path::PathBuf {
        let p = dir.join(format!("{name}.stl"));
        let v = |x: f64, y: f64, z: f64| [x * size[0], y * size[1], z * size[2]];
        let c = [v(0., 0., 0.), v(1., 0., 0.), v(1., 1., 0.), v(0., 1., 0.), v(0., 0., 1.), v(1., 0., 1.), v(1., 1., 1.), v(0., 1., 1.)];
        let f = [[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6], [1, 2, 6], [1, 6, 5], [0, 4, 7], [0, 7, 3]];
        let mut s = String::from("solid box\n");
        for t in f {
            s += "facet normal 0 0 0\nouter loop\n";
            for k in t {
                s += &format!("vertex {} {} {}\n", c[k][0], c[k][1], c[k][2]);
            }
            s += "endloop\nendfacet\n";
        }
        s += "endsolid box\n";
        std::fs::write(&p, s).unwrap();
        p
    }

    #[test]
    fn every_template_makes_a_case_from_its_defaults() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-newcase-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stl = box_stl(&dir);
        let forms = list();
        assert!(forms.len() >= 2, "{forms:?}");
        for (k, f) in forms.iter().enumerate() {
            let mut d = NewCaseDialog::new(forms.clone());
            d.open_at(Some(k));
            // a required file must be given; then the defaults make the case
            if f.inputs.iter().any(|i| i.kind == "file" && i.required) {
                assert!(d.create().unwrap_err().contains("pick the file"), "{}", f.id);
            }
            for (i, e) in f.inputs.iter().zip(d.entries.iter_mut()) {
                if i.files.iter().any(|x| x == "stl") {
                    *e = Entry::Text(stl.display().to_string());
                }
            }
            let Ok(Create::Template(inputs)) = d.create() else { panic!("{}: {:?}", f.id, d.create()) };
            let mut s = fluidcraft_api::Session::default();
            let r = fluidcraft_api::execute(&mut s, "template.apply", json!({ "inputs": inputs })).unwrap_or_else(|e| panic!("{}: {}", f.id, e.message));
            assert!(r.json["notes"].as_array().is_none_or(|n| n.iter().all(|x| !x.as_str().unwrap_or("").contains("could not"))), "{}: {}", f.id, r.json["notes"]);
            assert!(s.part.is_some(), "{}: the part is read", f.id);
            let first = first_input(&s.case, true);
            assert!(first.exists(&s.case), "{}: {first:?}", f.id);
            match f.id.as_str() {
                "free_fall_lifeboat" => {
                    assert!(is_setup_case(&s.case));
                    assert!(matches!(first, NodeId::Setup(_)), "{first:?}");
                    // the hull was read for its length
                    let sea = s.case.setup.regions.iter().find_map(|r| r.sea_mesh.as_ref()).unwrap();
                    assert!((sea.hull_length - 8.0).abs() < 1e-9, "{}", sea.hull_length);
                }
                "wind_tunnel" => {
                    assert!(!is_setup_case(&s.case));
                    assert_eq!(s.case.tunnel.speed, 10.0);
                }
                // (the box has no openings, so it is the fluid)
                "internal_flow" => {
                    assert!(!is_setup_case(&s.case) && s.case.fluid_inside());
                    assert_eq!(s.case.tunnel.speed, 1.0);
                }
                // the tunnel is ready for the runs, at the fidelity the form shows
                "wind_comfort" => {
                    assert!(!is_setup_case(&s.case) && s.case.wind_comfort.is_some());
                    assert_eq!(fluidcraft::preflight::level_of(&s.case), Some(fluidcraft::preflight::Level::Draft));
                }
                "wind_on_building" => {
                    let ground = s.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).find(|b| b.name == "Ground");
                    assert!(ground.is_some_and(|b| b.roughness.is_some()) && s.case.tunnel.speed == 10.0);
                }
                "hot_part" => {
                    assert_eq!(s.case.setup.solids.len(), 1);
                    assert_eq!(s.case.headline_report().map(|r| r.name.as_str()), Some("Highest temperature of box"));
                }
                _ => panic!("nothing is said of {} here", f.id),
            }
        }
        // the empty case
        let mut d = NewCaseDialog::new(forms.clone());
        d.open_at(None);
        assert_eq!(d.create(), Ok(Create::Empty));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// What a pump gives is a flow. It goes in the box of the speed, and its unit says which of them it is.
    #[test]
    fn a_flow_goes_where_the_speed_in_a_pipe_is_typed() {
        let forms = list();
        let k = forms.iter().position(|f| f.id == "internal_flow").unwrap();
        let at = forms[k].inputs.iter().position(|i| i.name == "speed").unwrap();
        let i = &forms[k].inputs[at];
        assert!(i.or_words.contains("L/min") && i.or_words.contains("kg/s"), "{i:?}");
        for (typed, name, si) in [
            ("3", "speed", 3.0),
            ("3.6 km/h", "speed", 1.0),
            ("120 L/min", "flow", 0.002),
            ("7.2 m³/h", "flow", 0.002),
            ("2 kg/s", "mass_flow", 2.0),
            ("7.2 t/h", "mass_flow", 2.0),
        ] {
            let (of, v) = number(i, typed).unwrap();
            assert!(of == name && (v / si - 1.0).abs() < 1e-9, "{typed}: {of} {v}");
        }
        // what is none of them is refused as in every box, and another box takes its own unit only
        assert!(number(i, "3 kg").is_err() && number(i, "fast").is_err());
        let tunnel = forms.iter().find(|f| f.id == "wind_tunnel").unwrap();
        assert!(number(tunnel.inputs.iter().find(|i| i.name == "speed").unwrap(), "120 L/min").is_err());
        // the case is made with the flow, and its speed is left out
        let dir = std::env::temp_dir().join(format!("fluidcraft-newcase-flow-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut d = NewCaseDialog::new(forms.clone());
        d.open_at(Some(k));
        for (_, e) in forms[k].inputs.iter().zip(d.entries.iter_mut()).filter(|(i, _)| i.kind == "file") {
            *e = Entry::Text(box_stl(&dir).display().to_string());
        }
        d.entries[at] = Entry::Text("120 L/min".into());
        let Ok(Create::Template(j)) = d.create() else { panic!("{:?}", d.create()) };
        assert!((j["flow"].as_f64().unwrap() - 0.002).abs() < 1e-12 && j.get("speed").is_none(), "{j}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_part_says_how_large_it_is_before_the_case_is_made() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-newcase-size-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let forms = list();
        let k = forms.iter().position(|f| f.id == "wind_tunnel").unwrap();
        let mut d = NewCaseDialog::new(forms.clone());
        d.open_at(Some(k));
        d.read_part(k);
        assert!(d.part_size(None).is_none() && d.create().is_ok(), "no part yet: imported later");
        let part = forms[k].inputs.iter().position(|i| i.kind == "file").unwrap();
        let name = |d: &mut NewCaseDialog, file: &Path| {
            d.entries[part] = Entry::Text(file.display().to_string());
            d.read_part(k);
        };
        // an STL file: the guess is told, and a unit picked shows what it makes
        name(&mut d, &box_stl(&dir));
        assert_eq!(d.part_size(None), Some(Ok("8 × 2 × 2 m, if the file is in m".into())));
        assert_eq!(d.part_size(Some(0.001)), Some(Ok("0.008 × 0.002 × 0.002 m".into())));
        // a 3MF file carries its unit, whatever is picked
        let file = dir.join("ball.3mf");
        let tris = vec![[[0.0; 3], [0.1, 0.0, 0.0], [0.0, 0.2, 0.0]], [[0.0; 3], [0.0, 0.2, 0.0], [0.0, 0.0, 0.3]]];
        fluidcraft::threemf::write(&file, &[fluidcraft::threemf::Body { name: "Ball".into(), tris, ..Default::default() }]).unwrap();
        name(&mut d, &file);
        assert_eq!(d.part_size(Some(0.001)), Some(Ok("0.1 × 0.2 × 0.3 m".into())));
        assert!(d.create().is_ok());
        // a building is larger than most parts, and the file goes with you to another card
        let k = forms.iter().position(|f| f.id == "wind_on_building").unwrap();
        name(&mut d, &stl(&dir, "house", [32.0, 8.0, 8.0]));
        assert_eq!(d.part_size(None), Some(Ok("0.032 × 0.008 × 0.008 m, if the file is in mm".into())));
        d.select(Some(k));
        d.read_part(k);
        assert_eq!(d.part_size(None), Some(Ok("32 × 8 × 8 m, if the file is in m".into())));
        // and a heat sink is smaller
        let k = forms.iter().position(|f| f.id == "hot_part").unwrap();
        name(&mut d, &stl(&dir, "sink", [14.0, 14.0, 6.0]));
        assert_eq!(d.part_size(None), Some(Ok("14 × 14 × 6 m, if the file is in m".into())));
        d.select(Some(k));
        d.read_part(k);
        assert_eq!(d.part_size(None), Some(Ok("0.014 × 0.014 × 0.006 m, if the file is in mm".into())));
        d.open_at(Some(k));
        assert!(d.create().unwrap_err().contains("pick the file"), "a new case starts without a part");
        d.open_at(Some(forms.iter().position(|f| f.id == "wind_tunnel").unwrap()));
        // a file that cannot be read says so here, and makes no case
        let file = dir.join("box.obj");
        std::fs::write(&file, "v 0 0 0\n").unwrap();
        name(&mut d, &file);
        let Some(Err(e)) = d.part_size(None) else { panic!("an OBJ file is not read") };
        assert!(e.contains("STL, 3MF and STEP files"), "{e}");
        assert_eq!(d.create(), Err(e));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// What one pass of the dialog writes and where, after `events`, and the case it asks for.
    fn pass(ctx: &egui::Context, d: &mut NewCaseDialog, events: Vec<egui::Event>) -> (Vec<(String, egui::Pos2)>, Option<Create>) {
        fn walk(s: &egui::Shape, out: &mut Vec<(String, egui::Pos2)>) {
            match s {
                egui::Shape::Text(t) => out.push((t.galley.text().trim().to_string(), t.pos)),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let window = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1200.0, 900.0));
        let (mut texts, mut made) = (vec![], None);
        let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(window), events, ..Default::default() }, |ui| made = d.show(ui.ctx()));
        std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut texts));
        out.drop_without_applying_deltas();
        (texts, made)
    }

    #[test]
    fn create_stays_where_it_is_when_a_part_is_read_and_enter_is_as_good() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-newcase-enter-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = box_stl(&dir);
        let forms = list();
        let mut d = NewCaseDialog::new(forms.clone());
        d.open_at(forms.iter().position(|f| f.id == "hot_part"));
        let ctx = egui::Context::default();
        let settled = |d: &mut NewCaseDialog| (0..6).map(|_| pass(&ctx, d, vec![]).0).last().unwrap();
        let at = |texts: &[(String, egui::Pos2)], t: &str| texts.iter().find(|x| x.0 == t).unwrap_or_else(|| panic!("{t}: {texts:?}")).1;

        let empty = settled(&mut d);
        at(&empty, "shown when you have chosen a part");
        let field = at(&empty, "Part") + egui::vec2(180.0, 6.0);
        let press = |pressed| egui::Event::PointerButton { pos: field, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        pass(&ctx, &mut d, vec![egui::Event::PointerMoved(field), press(true)]);
        pass(&ctx, &mut d, vec![press(false)]);
        assert_eq!(pass(&ctx, &mut d, vec![egui::Event::Text(file.display().to_string())]).1, None, "typing makes nothing");
        let read = settled(&mut d);
        assert!(read.iter().any(|t| t.0.starts_with("0.008 × 0.002 × 0.002 m")), "{read:?}");
        assert_eq!(at(&read, "Create"), at(&empty, "Create"));

        let enter = egui::Event::Key { key: egui::Key::Enter, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() };
        let Some(Create::Template(j)) = pass(&ctx, &mut d, vec![enter]).1 else { panic!("Enter makes the case") };
        assert_eq!((j["template"].as_str(), j["part"].as_str()), (Some("hot_part"), file.to_str()), "{j}");
        assert!(!d.open);
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// A map says how many buildings it has and how large they are, and has no unit to pick.
    #[test]
    fn a_map_says_which_buildings_it_has() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-newcase-map-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // 22 × 22 m each at 60° north, 56 m from one to the next
        let building = |west: f64, height: f64| {
            let (east, south, north) = (west + 0.0004, 60.0, 60.0002);
            json!({"type": "Feature", "properties": {"building": "yes", "height": height}, "geometry": {"type": "Polygon", "coordinates": [[[west, south], [east, south], [east, north], [west, north], [west, south]]]}})
        };
        let map = |name: &str, features: Value| {
            let f = dir.join(name);
            std::fs::write(&f, json!({"type": "FeatureCollection", "features": features}).to_string()).unwrap();
            f.display().to_string()
        };
        let forms = list();
        let k = forms.iter().position(|f| f.id == "wind_comfort").unwrap();
        let mut d = NewCaseDialog::new(forms.clone());
        d.open_at(Some(k));
        d.entries[0] = Entry::Text(map("town.geojson", json!([building(10.0, 18.0), building(10.001, 9.0)])));
        d.read_part(k);
        assert_eq!(d.part_size(Some(1.0)), Some(Ok("2 buildings on 78 × 22 m, the tallest 18 m".into())));
        let past = crate::app::past_the_window(660.0, |ui| {
            d.form(ui, k);
        });
        assert!(past.is_empty(), "{past:?}");
        let texts = crate::app::texts_on(660.0, |ui| {
            d.form(ui, k);
        });
        for t in ["Buildings", "Terrain", "Fidelity", "Weather file", "Size", "2 buildings on 78 × 22 m, the tallest 18 m"] {
            assert!(texts.iter().any(|x| x.0 == t), "no {t:?}: {texts:?}");
        }
        let Ok(Create::Template(inputs)) = d.create() else { panic!("{:?}", d.create()) };
        let mut s = fluidcraft_api::Session::default();
        let r = fluidcraft_api::execute(&mut s, "template.apply", json!({ "inputs": inputs })).unwrap().json;
        assert!(r["part_not_read"].is_null() && s.case.tunnel.parts.len() == 1 && s.case.wind_comfort.is_some(), "{r}");
        // one without buildings makes no case
        d.entries[0] = Entry::Text(map("sea.json", json!([])));
        d.read_part(k);
        let Some(Err(e)) = d.part_size(None) else { panic!("there is nothing in it") };
        assert_eq!(d.create(), Err(e));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_lifeboat_template_is_not_offered() {
        let all = list();
        assert!(all.iter().any(|f| f.id == "free_fall_lifeboat"), "the template itself stays");
        let shown = offered(all);
        assert_eq!(
            shown.iter().map(|f| f.title.as_str()).collect::<Vec<_>>(),
            ["Wind tunnel", "Flow inside a part", "Wind on a building", "Wind comfort round buildings", "Cooling a hot part"]
        );
    }

    #[test]
    fn inputs_are_read_in_their_units() {
        let forms = list();
        let k = forms.iter().position(|f| f.id == "free_fall_lifeboat").unwrap();
        let mut d = NewCaseDialog::new(forms.clone());
        d.open_at(Some(k));
        let at = |name: &str| forms[k].inputs.iter().position(|i| i.name == name).unwrap();
        // the ramp angle is shown in degrees and sent in radians
        assert_eq!(d.entries[at("ramp_angle")], Entry::Text("35".into()));
        d.entries[at("ramp_angle")] = Entry::Text("30".into());
        d.entries[at("mass")] = Entry::Text("12 t".into());
        d.entries[at("hull")] = Entry::Text(std::env::current_exe().unwrap().display().to_string());
        let Ok(Create::Template(j)) = d.create() else { panic!() };
        assert!((j["ramp_angle"].as_f64().unwrap() - 30f64.to_radians()).abs() < 1e-12);
        assert_eq!(j["mass"], 12000.0);
        assert!(j.get("hull_length").is_none(), "left empty: read from the hull file");
        d.entries[at("mass")] = Entry::Text("12 m".into());
        assert!(d.create().unwrap_err().starts_with("Mass"));
        // in the units you prefer, and the default itself where nothing else was typed
        use fluidcraft_case::units::{preferring, Preferred};
        let b = forms.iter().position(|f| f.id == "wind_on_building").unwrap();
        let speed = forms[b].inputs.iter().position(|i| i.name == "speed").unwrap();
        d.open_at(Some(b));
        let default = forms[b].inputs[speed].default.clone();
        assert_eq!((&d.entries[speed], &default), (&Entry::Text("10".into()), &json!(10.0)));
        for (preset, shown, typed) in [("SI (mm, km/h, °C, kN)", "36", 10.0 / 3.6), ("US (ft, kn, °F, lbf, psi)", "19.4384", 10.0 * 1852.0 / 3600.0)] {
            preferring(Preferred::preset(preset).unwrap(), || {
                d.open_at(Some(b));
                assert_eq!(d.entries[speed], Entry::Text(shown.into()), "{preset}");
                let sent = |d: &NewCaseDialog| inputs(&d.forms[b], &d.entries).map(|j| j["speed"].as_f64().unwrap());
                d.entries[0] = Entry::Text(std::env::current_exe().unwrap().display().to_string());
                assert_eq!(sent(&d), Ok(10.0), "{preset}");
                d.entries[speed] = Entry::Text("10".into());
                assert!((sent(&d).unwrap() - typed).abs() < 1e-9, "{preset}");
            });
        }
        // the wind tunnel's units may be left to a guess
        let w = forms.iter().position(|f| f.id == "wind_tunnel").unwrap();
        d.open_at(Some(w));
        let Ok(Create::Template(j)) = d.create() else { panic!() };
        assert!(j.get("scale").is_none() && j.get("part").is_none(), "{j}");
    }
}
