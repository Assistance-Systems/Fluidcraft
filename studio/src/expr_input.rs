// SPDX-License-Identifier: AGPL-3.0-or-later
//! Numbers that follow parameters (ƒx), and the panel of a parameter.
//!
//! A number that can follow an expression has a small "ƒx" button after it ([`Fx`]). The button
//! turns the number into an expression box: type `${U_inf} * 2` or `U_inf * cos(alpha)`, with
//! units where you like; Tab completes a parameter's name from the list that opens as you type.
//! The box shows what the expression comes to, or what is wrong with it in red (kept until you
//! put it right). When you are done (Enter, or a click elsewhere) the number follows the
//! expression (`value.bind`). "×", or emptying the box, lets it go again with the value it has
//! (`value.unbind`); Esc puts the box back as it was. A number that follows an expression shows
//! the expression instead of the number. (STAR-CCM+: a value defined by an expression of global
//! parameters; Fluent: an input parameter or a named expression in a field.)
//!
//! [`parameter_props`] is the panel of a parameter of Tools > Parameters: its name, its value (a
//! number with a unit, or an expression of other parameters), what it is for, and what uses it.

use crate::tree::{Command, NodeId};
use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, Edit, Kind};
use fluidcraft_case::params::{self, ParamError, Parameter, Problem, Values};
use fluidcraft_case::units::{parse_unit, Dim, Quantity};
use serde_json::json;

/// A box being typed in, kept in egui's memory between frames.
#[derive(Clone, Default)]
struct Draft {
    text: String,
    /// Give the box the keyboard on the next frame.
    focus: bool,
}

/// A number of the node that follows an expression, and what the expression comes to.
struct Bound {
    field: String,
    expression: String,
    value: Result<Quantity, String>,
}

/// The ƒx fields of one node of the case, named by its path (`regions/Tunnel/Inlet`,
/// `stopping/Max steps`, `tunnel`). Made from the case before the node's panel is drawn (the
/// panel may change the case as it goes); what it asks for (bind, unbind) goes to the caller's
/// list of commands.
pub struct Fx {
    node: String,
    bound: Vec<Bound>,
    /// The node's numbers a binding can follow, and what kind each is.
    numbers: Vec<(String, Option<Dim>)>,
    values: Values,
    /// The numbers of the node that have a table in time, and whether they can follow one now.
    tables: Vec<(String, Result<(), String>)>,
    /// The numbers of the node that take a function of the position and the time, whether they can
    /// follow one now, and whether they do.
    functions: Vec<(String, Result<(), String>, bool)>,
}

impl Fx {
    pub fn of(case: &Case, node: &str) -> Fx {
        let values = case.parameter_values();
        let bound = fluidcraft_api::parameters::bound_fields(case, node)
            .into_iter()
            .map(|(field, b)| Bound { value: case.check_binding(&values, b).map_err(|e| e.to_string()), field, expression: b.expression.clone() })
            .collect();
        let tables = ["speed", "thermal.value"].into_iter().filter_map(|f| crate::given::support(case, node, f).map(|s| (f.to_string(), s.can))).collect();
        let functions = crate::given::function_fields(case, node).into_iter().map(|f| (crate::given::function_support(case, node, &f), crate::given::follows_function(case, node, &f), f)).map(|(can, now, f)| (f, can, now)).collect();
        Fx { node: node.trim_matches('/').to_string(), bound, numbers: case.node_quantities(node), values, tables, functions }
    }

    /// These numbers too can follow an expression, though the node does not have them yet (an
    /// automatic size of a mesh, which `value.bind` sets first).
    pub fn also(mut self, fields: impl IntoIterator<Item = String>) -> Fx {
        let node = &self.node;
        let kind = |f: String| {
            let dim = params::field_dim(node, &f);
            (f, dim)
        };
        self.numbers.extend(fields.into_iter().map(kind));
        self
    }

    /// The path of the node.
    pub fn node(&self) -> &str {
        &self.node
    }

    /// Whether `field` can follow a table in time ("Given as"), or why not.
    fn table(&self, field: &str) -> Result<(), String> {
        self.tables.iter().find(|(f, _)| f == field).map_or_else(|| Err(crate::given::NO_TABLE.to_string()), |(_, c)| c.clone())
    }

    /// Whether `field` can follow a function of the position and the time, or why not, and whether it
    /// does.
    pub fn function(&self, field: &str) -> (Result<(), String>, bool) {
        self.functions.iter().find(|(f, ..)| f == field).map_or_else(|| (Err(crate::given::NO_FUNCTION.to_string()), false), |(_, can, now)| (can.clone(), *now))
    }

    fn id(&self, field: &str) -> egui::Id {
        egui::Id::unique(("ƒx", self.node.as_str(), field))
    }

    fn bound(&self, field: &str) -> Option<&Bound> {
        self.bound.iter().find(|b| b.field == field)
    }

    /// Can number `field` follow an expression?
    pub fn can_bind(&self, field: &str) -> bool {
        self.numbers.iter().any(|(f, _)| f == field) || self.bound(field).is_some()
    }

    pub fn is_bound(&self, field: &str) -> bool {
        self.bound(field).is_some()
    }

    /// Is `field` shown as an expression box: it follows an expression, or its ƒx button was
    /// pressed?
    pub fn active(&self, ui: &egui::Ui, field: &str) -> bool {
        self.is_bound(field) || ui.data(|d| d.get_temp::<Draft>(self.id(field)).is_some())
    }

    /// Show `field` as an expression box from the next frame on, with the keyboard if `focus`.
    pub fn open(&self, ui: &egui::Ui, field: &str, focus: bool) {
        ui.data_mut(|d| d.insert_temp(self.id(field), Draft { text: String::new(), focus }));
    }

    /// The ƒx button after a number, which turns it into an expression box; nothing when the
    /// number cannot follow one.
    pub fn button(&self, ui: &mut egui::Ui, field: &str) {
        if self.can_bind(field) && fx_button(ui).clicked() {
            self.open(ui, field, true);
        }
    }

    /// Number `field`: `number` draws it, followed by the ƒx button; or the expression box
    /// takes its place.
    pub fn number(&self, ui: &mut egui::Ui, field: &str, out: &mut Vec<Command>, number: impl FnOnce(&mut egui::Ui)) {
        if self.active(ui, field) {
            self.expression(ui, field, out);
        } else {
            number(ui);
            self.button(ui, field);
        }
    }

    /// What `text` comes to as the value of a field of dimension `want`, or what is wrong.
    fn check(&self, text: &str, want: Option<Dim>) -> Result<Quantity, String> {
        let q = self.values.eval(text).map_err(|e| e.to_string())?;
        params::fits(q, want).map(|()| q)
    }

    fn unbind(&self, field: &str) -> Command {
        Command::Exec("value.unbind".into(), json!({"node": self.node, "field": field}))
    }

    /// The command that makes number `field` follow `expression` (`value.bind`).
    pub fn bind(&self, field: &str, expression: &str) -> Command {
        Command::Exec("value.bind".into(), json!({"node": self.node, "field": field, "expression": expression}))
    }

    /// The parameters' values now, for a number box that takes an expression of them.
    pub fn values(&self) -> &Values {
        &self.values
    }

    /// The expression box of `field`: the expression, what it comes to or what is wrong with
    /// it, and "×" to let the number go.
    pub fn expression(&self, ui: &mut egui::Ui, field: &str, out: &mut Vec<Command>) {
        self.expression_in(ui, field, None, out);
    }

    /// The expression box of `field`, saying what it comes to in `unit`, the unit the number is
    /// shown in ("= 36 km/h" for a speed shown in km/h), when it is a value of that unit's kind;
    /// otherwise in SI units.
    pub fn expression_in(&self, ui: &mut egui::Ui, field: &str, unit: Option<&str>, out: &mut Vec<Command>) {
        let id = self.id(field);
        let bound = self.bound(field);
        let want = self.numbers.iter().find(|(f, _)| f == field).map_or_else(|| params::field_dim(&self.node, field), |(_, d)| *d);
        let saved = ui.data(|d| d.get_temp::<Draft>(id));
        let mut d = saved.clone().unwrap_or_else(|| Draft { text: bound.map(|b| b.expression.clone()).unwrap_or_default(), focus: false });
        let check = |text: &str| match text.trim() {
            "" => None,
            t => match bound.filter(|b| b.expression == t) {
                Some(b) => Some(b.value.clone()),
                None => Some(self.check(t, want)),
            },
        };
        let red = matches!(check(&d.text), Some(Err(_)));
        ui.label(RichText::new("ƒx").small().color(ui.visuals().hyperlink_color)).on_hover_text(tip());
        let mut te = egui::TextEdit::singleline(&mut d.text).desired_width(140.0).hint_text("e.g. ${U_inf} * 2");
        if red {
            te = te.text_color(crate::preflight::ERR);
        }
        let r = complete(ui, id, te, &self.values, None);
        // Given as: back to a number, or on to a function or a table
        let mut elsewhere = None;
        let (function, follows) = self.function(field);
        let given = if follows { crate::given::Given::Function } else { crate::given::Given::Expression };
        let ways = crate::given::Ways { expression: Ok(()), function, table: self.table(field) };
        r.context_menu(|ui| elsewhere = crate::given::menu(ui, given, &ways));
        if follows && elsewhere.is_some() {
            out.push(crate::given::set_function(&self.node, field, None));
        }
        match elsewhere {
            Some(crate::given::Given::Number) => {
                ui.data_mut(|m| m.remove::<Draft>(id));
                if bound.is_some() {
                    out.push(self.unbind(field));
                }
                return;
            }
            // (the function has what the expression comes to as its value)
            Some(crate::given::Given::Function) => crate::given::open_function(ui, &self.node, field),
            Some(crate::given::Given::Table) => {
                ui.data_mut(|m| m.remove::<Draft>(id));
                crate::given::open_picker(ui, &self.node, field);
                return;
            }
            _ => {}
        }
        if d.focus {
            r.request_focus();
            d.focus = false;
        }
        let text = d.text.trim().to_string();
        let now = check(&text);
        match &now {
            Some(Ok(q)) => {
                ui.label(RichText::new(format!("= {}", in_unit(*q, unit))).weak());
            }
            Some(Err(m)) => {
                // the hover says what is wrong (egui's own fonts have no warning sign)
                ui.label(RichText::new("!").strong().color(crate::preflight::ERR)).on_hover_text(m);
            }
            None => {}
        }
        let x = ui.add(egui::Button::new(RichText::new("×").small()).frame(false)).on_hover_text(if bound.is_some() {
            "Unbind: the number keeps the value it has now and is yours to change again"
        } else {
            "Back to a plain number"
        });
        // pressed: the box loses the keyboard on the same frame, which must not bind it first
        if x.clicked() || x.is_pointer_button_down_on() {
            ui.data_mut(|m| m.remove::<Draft>(id));
            if bound.is_some() {
                out.push(self.unbind(field));
            }
            return;
        }
        if r.has_focus() {
            ui.data_mut(|m| m.insert_temp(id, d));
            return;
        }
        if r.lost_focus() {
            ui.data_mut(|m| m.remove::<Draft>(id));
            if ui.input(|i| i.key_pressed(egui::Key::Escape)) || bound.is_some_and(|b| b.expression == text) {
                return;
            }
            match now {
                None if bound.is_some() => out.push(self.unbind(field)),
                None => {}
                Some(Ok(_)) => out.push(Command::Exec("value.bind".into(), json!({"node": self.node, "field": field, "expression": text}))),
                // kept, in red, to be put right or let go with ×
                Some(Err(_)) => {
                    ui.data_mut(|m| m.insert_temp(id, d));
                }
            }
            return;
        }
        if saved.is_some() {
            ui.data_mut(|m| m.insert_temp(id, d));
        }
    }
}

/// `q` in `unit` when it is a value of that unit's kind ("36 km/h"), else in SI units.
pub fn in_unit(q: Quantity, unit: Option<&str>) -> String {
    match unit.map(str::trim).filter(|u| parse_unit(u).is_ok_and(|(_, d)| d == q.dim)) {
        Some(u) => Quantity::format(q.si, u).unwrap_or_else(|_| params::format(q)),
        None => params::format(q),
    }
}

/// What the ƒx button and box say on hover, from the glossary.
fn tip() -> String {
    fluidcraft_api::glossary::lookup("Bound value (ƒx)").map(fluidcraft_api::glossary::tooltip).unwrap_or_else(|| "Follow an expression of the parameters".into())
}

fn fx_button(ui: &mut egui::Ui) -> egui::Response {
    ui.add(egui::Button::new(RichText::new("ƒx").small().weak()).frame(false)).on_hover_text(tip())
}

/// Text box `te` (id `id`) that completes the parameters' names: a list of those that start with
/// what is typed opens below it; Tab takes the one picked (the arrows move). `except`: a name
/// not to offer (the parameter being typed).
pub(crate) fn complete(ui: &mut egui::Ui, id: egui::Id, te: egui::TextEdit<'_>, values: &Values, except: Option<&str>) -> egui::Response {
    let o = egui::CompletionPopup::new(id)
        .word_boundary(|c| !(c.is_alphanumeric() || matches!(c, '_' | '$' | '{')))
        .accept_keys([egui::Key::Tab])
        .show(ui, te, |q| suggestions(q, values, except));
    o.text_edit.response.response
}

/// The parameters whose name starts with the word being typed, each with its value.
fn suggestions(q: &egui::CompletionQuery<'_>, values: &Values, except: Option<&str>) -> Vec<egui::Suggestion> {
    let (braced, typed) = match q.word.strip_prefix("${").or_else(|| q.word.strip_prefix('$')) {
        Some(w) => (true, w),
        None => (false, q.word),
    };
    // a word right after a number is its unit (10 m/s), not a parameter
    let before = q.text.chars().take(q.word_range.start.0).filter(|c| !c.is_whitespace()).last();
    if typed.contains(['$', '{']) || (!braced && (typed.is_empty() || before.is_some_and(|c| c.is_ascii_digit() || c == '.'))) {
        return vec![];
    }
    let low = typed.to_lowercase();
    values
        .names()
        .filter(|n| Some(*n) != except && n.to_lowercase().starts_with(&low) && (braced || *n != typed))
        .map(|n| {
            let insert = if braced || !params::is_word(n) { params::reference(n) } else { n.to_string() };
            egui::Suggestion::new(insert).content(n.to_string()).description(value_text(values, n))
        })
        .collect()
}

/// "= 12 m/s", or "?" for a parameter with a problem.
fn value_text(values: &Values, name: &str) -> String {
    match values.get(name) {
        Some(Ok(q)) => format!("= {}", params::format(*q)),
        _ => "?".into(),
    }
}

/// What "New parameter" asks for: a parameter with a free name and the value 1, then its name to
/// type in the tree.
pub fn new_parameter(case: &Case) -> Vec<Command> {
    let name = (1..).map(|i| format!("Parameter{i}")).find(|n| case.parameters.find(n).is_none()).unwrap_or_default();
    vec![Command::Exec("parameter.add".into(), json!({"name": name, "value": "1"})), Command::StartRename(NodeId::obj(Kind::Parameter, &name))]
}

/// The panel of parameter `name`: its name, value and description, what it comes to, and what
/// uses it (a click goes there). Returns what it asks for.
pub fn parameter_props(ui: &mut egui::Ui, case: &Case, name: &str) -> Vec<Command> {
    let mut out = vec![];
    let Some(p) = case.parameters.by_name(name) else { return out };
    let values = case.parameter_values();
    egui::Grid::new(("parameter", name)).num_columns(2).striped(true).spacing([10.0, 6.0]).show(ui, |ui| {
        crate::app::field(ui, "Name");
        if let Some(new) = typed(ui, egui::Id::unique(("parameter name", name)), &p.name, 170.0, "", |t| params::check_name(t).map(|_| ())) {
            out.push(Command::Edit(Edit::Rename { kind: Kind::Parameter, name: name.into(), new_name: new }));
        }
        ui.end_row();
        crate::app::field(ui, "Value").on_hover_text(fluidcraft_api::glossary::lookup("Expression").map(fluidcraft_api::glossary::tooltip).unwrap_or_default());
        ui.vertical(|ui| value_box(ui, case, p, &values, &mut out));
        ui.end_row();
        crate::app::field(ui, "Description");
        if let Some(new) = typed(ui, egui::Id::unique(("parameter description", name)), &p.description, 220.0, "what it is for", |_| Ok(())) {
            out.push(Command::Exec("parameter.set".into(), json!({"name": name, "description": new})));
        }
        ui.end_row();
        crate::app::field(ui, "Used by").on_hover_text(tip());
        ui.vertical(|ui| used_by(ui, case, name, &values, &mut out));
        ui.end_row();
    });
    ui.add_space(6.0);
    ui.weak("Type a value with its unit (36 km/h, 1.2 kg/m^3, 5 deg) or an expression of other parameters (0.5 * rho * U_inf^2). A number of the case follows a parameter through the ƒx button beside it.");
    out
}

/// The value of parameter `p`: its expression as typed, what it comes to, or what is wrong.
fn value_box(ui: &mut egui::Ui, case: &Case, p: &Parameter, values: &Values, out: &mut Vec<Command>) {
    let id = egui::Id::unique(("parameter value", p.name.as_str()));
    let saved = ui.data(|d| d.get_temp::<Draft>(id));
    let mut d = saved.clone().unwrap_or_else(|| Draft { text: p.expression.clone(), focus: false });
    // the parameter's value with `text` as its expression
    let result = |text: &str| -> Result<Quantity, ParamError> {
        let mut all = case.parameters.0.clone();
        if let Some(x) = all.iter_mut().find(|x| x.name == p.name) {
            x.expression = text.trim().to_string();
        }
        Values::of(&all).get(&p.name).cloned().unwrap_or(Ok(Quantity { si: 0.0, dim: Dim::NONE }))
    };
    // a problem of a parameter it uses is that one's to put right
    let blocks = |r: &Result<Quantity, ParamError>| matches!(r, Err(e) if e.problem != Problem::Depends);
    let red = blocks(&result(&d.text));
    let mut te = egui::TextEdit::singleline(&mut d.text).desired_width(200.0).hint_text("e.g. 12 m/s");
    if red {
        te = te.text_color(crate::preflight::ERR);
    }
    let r = complete(ui, id, te, values, Some(&p.name));
    let text = d.text.trim().to_string();
    let now = result(&text);
    let mut fix = None;
    match &now {
        Ok(q) => {
            ui.label(RichText::new(format!("= {}", params::format(*q))).weak()).on_hover_text(params::describe_dim(q.dim));
        }
        Err(e) => {
            ui.colored_label(if blocks(&now) { crate::preflight::ERR } else { crate::preflight::WARN }, &e.message);
            if !e.hint.is_empty() {
                ui.weak(&e.hint);
            }
            if let Some(f) = &e.fixed {
                if ui.small_button(format!("Use {f}")).clicked() {
                    fix = Some(f.clone());
                }
            }
        }
    }
    if let Some(f) = fix {
        ui.data_mut(|m| m.remove::<Draft>(id));
        out.push(Command::Exec("parameter.set".into(), json!({"name": p.name, "value": f})));
        return;
    }
    if r.has_focus() {
        ui.data_mut(|m| m.insert_temp(id, d));
        return;
    }
    if r.lost_focus() {
        ui.data_mut(|m| m.remove::<Draft>(id));
        if ui.input(|i| i.key_pressed(egui::Key::Escape)) || text == p.expression {
            return;
        }
        if blocks(&now) {
            // kept, in red, to be put right
            ui.data_mut(|m| m.insert_temp(id, d));
        } else {
            out.push(Command::Exec("parameter.set".into(), json!({"name": p.name, "value": text})));
        }
        return;
    }
    if saved.is_some() {
        ui.data_mut(|m| m.insert_temp(id, d));
    }
}

/// The parameters and the numbers that use parameter `name`, each a link to it; a number whose
/// expression does not work is red, and says why on hover.
fn used_by(ui: &mut egui::Ui, case: &Case, name: &str, values: &Values, out: &mut Vec<Command>) {
    let params_using = case.parameters_using(name);
    let bindings = case.bindings_using(name);
    let reports = case.reports_using(name);
    if params_using.is_empty() && bindings.is_empty() && reports.is_empty() {
        ui.weak("nothing yet: use it in another parameter, by ƒx beside a number, or in an expression report");
        return;
    }
    for q in params_using {
        if ui.link(format!("parameter {q}")).clicked() {
            out.push(Command::Select(NodeId::obj(Kind::Parameter, q)));
        }
    }
    for r in reports {
        if ui.link(format!("report {r}")).clicked() {
            out.push(Command::Select(NodeId::obj(Kind::Report, r)));
        }
    }
    for b in bindings {
        let path = fluidcraft::bindings::binding_tree_node(case, b);
        let node = crate::setuptree::node_of(case, &path.0);
        let at = node.as_ref().map(|n| n.label()).unwrap_or_else(|| path.0.rsplit('/').next().unwrap_or("").to_string());
        let mut t = RichText::new(format!("{at}: {}", field_words(&b.field)));
        let mut about = format!("{} {} = {}", b.node, b.field, b.expression);
        if let Err(e) = case.check_binding(values, b) {
            t = t.color(crate::preflight::ERR);
            about = format!("{about}\n{e}");
        }
        let r = ui.add_enabled(node.is_some(), egui::Link::new(t)).on_hover_text(about);
        if let (true, Some(n)) = (r.clicked(), node) {
            out.push(Command::Select(n));
        }
    }
}

/// A field path in words: `initial.velocity.0` is "starting velocity X".
fn field_words(field: &str) -> String {
    let words: Vec<String> = field
        .split('.')
        .map(|s| match s {
            "0" => "X".into(),
            "1" => "Y".into(),
            "2" => "Z".into(),
            "rho" => "density".into(),
            "nu" => "kinematic viscosity".into(),
            "passes" => "flow-throughs".into(),
            "initial" => "starting".into(),
            s => s.replace('_', " "),
        })
        .collect();
    words.join(" ")
}

/// A text box that hands over what was typed once you are done (Enter, or a click elsewhere);
/// Esc puts the old text back. `check` says what is wrong with the text so far, in red.
fn typed(ui: &mut egui::Ui, id: egui::Id, shown: &str, width: f32, hint: &str, check: impl Fn(&str) -> Result<(), String>) -> Option<String> {
    let mut buf = ui.data(|d| d.get_temp::<String>(id)).unwrap_or_else(|| shown.to_string());
    let problem = if buf.trim() == shown.trim() { None } else { check(&buf).err() };
    let mut te = egui::TextEdit::singleline(&mut buf).id(id).desired_width(width).hint_text(hint);
    if problem.is_some() {
        te = te.text_color(crate::preflight::ERR);
    }
    let mut r = ui.add(te);
    if let Some(p) = &problem {
        r = r.on_hover_text(p);
    }
    if r.has_focus() {
        ui.data_mut(|d| d.insert_temp(id, buf));
        return None;
    }
    ui.data_mut(|d| d.remove::<String>(id));
    if !r.lost_focus() || ui.input(|i| i.key_pressed(egui::Key::Escape)) || buf.trim() == shown.trim() || problem.is_some() {
        return None;
    }
    Some(buf.trim().to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn case() -> Case {
        let mut c = Case::default();
        c.parameters.add(Parameter::new("U_inf", "36 km/h"));
        c.parameters.add(Parameter::new("Ulow", "2 m/s"));
        c.parameters.add(Parameter::new("Inlet speed", "3 m/s"));
        c
    }

    /// The names offered for `text` typed with the cursor at its end.
    fn offered(text: &str) -> Vec<String> {
        let c = case();
        let values = c.parameter_values();
        let start = text.char_indices().rfind(|(_, ch)| !(ch.is_alphanumeric() || matches!(ch, '_' | '$' | '{'))).map_or(0, |(i, _)| text[..i].chars().count() + 1);
        let end = text.chars().count();
        let word: String = text.chars().skip(start).collect();
        let q = egui::CompletionQuery { text, word: &word, word_range: egui::text::CharIndex(start)..egui::text::CharIndex(end) };
        suggestions(&q, &values, None).into_iter().map(|s| s.insert).collect()
    }

    #[test]
    fn names_are_completed_as_expressions_write_them() {
        assert_eq!(offered("2 * u"), ["U_inf", "Ulow"]);
        assert_eq!(offered("2 * U_"), ["U_inf"]);
        assert_eq!(offered("${U"), ["${U_inf}", "${Ulow}"]);
        assert_eq!(offered("I"), ["${Inlet speed}"], "a name of more than one word is written ${{…}}");
        // a whole name, a unit after a number, and nothing typed offer nothing
        assert!(offered("2 * U_inf").is_empty());
        assert!(offered("10 u").is_empty());
        assert!(offered("2 * ").is_empty());
    }

    #[test]
    fn a_new_parameter_gets_a_free_name() {
        let mut c = case();
        c.parameters.add(Parameter::new("Parameter1", "1"));
        let asked = new_parameter(&c);
        assert!(matches!(&asked[0], Command::Exec(id, p) if id == "parameter.add" && p["name"] == "Parameter2"));
        assert!(matches!(&asked[1], Command::StartRename(NodeId::Obj(Kind::Parameter, n)) if n == "Parameter2"));
    }

    /// The text painted by `draw` on its second frame (the first lays out).
    fn painted(mut draw: impl FnMut(&mut egui::Ui)) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let ctx = egui::Context::default();
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(700.0, 3000.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, &mut draw);
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        text
    }

    fn bound_case() -> Case {
        let mut c = case();
        c.bindings.push(fluidcraft_case::params::Binding { node: "tunnel".into(), field: "speed".into(), expression: "${U_inf}".into() });
        c.apply_bindings();
        c
    }

    #[test]
    fn the_tree_lists_the_parameters_under_tools() {
        let c = bound_case();
        let issues = c.issues();
        let (selected, mut renaming) = (NodeId::Solver, None);
        let badges = std::collections::HashMap::new();
        let t = painted(|ui| {
            let mut st = crate::tree::TreeState { selected: &selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy: false, reveal: false, issues: &issues, meshes: &badges, pass: None };
            assert!(crate::tree::tree(ui, &c, &mut st).is_empty(), "drawing asked for nothing");
        });
        for x in ["Tools", "Parameters", "U_inf = 10 m/s", "Inlet speed = 3 m/s"] {
            assert!(t.iter().any(|s| s == x), "{x} not in {t:?}");
        }
    }

    #[test]
    fn a_bound_number_shows_its_expression() {
        let c = bound_case();
        let fx = Fx::of(&c, "regions/Tunnel/Inlet");
        let mut asked = vec![];
        let t = painted(|ui| {
            ui.horizontal(|ui| {
                fx.number(ui, "speed", &mut asked, |ui| {
                    ui.label("NUMBER");
                })
            });
            ui.horizontal(|ui| {
                fx.number(ui, "direction.1", &mut asked, |ui| {
                    ui.label("OTHER");
                })
            });
        });
        assert!(asked.is_empty());
        for x in ["${U_inf}", "= 10 m/s", "OTHER", "ƒx"] {
            assert!(t.iter().any(|s| s == x), "{x} not in {t:?}");
        }
        assert!(!t.iter().any(|s| s == "NUMBER"), "{t:?}");
    }

    #[test]
    fn the_panel_of_a_parameter() {
        let c = bound_case();
        let t = painted(|ui| assert!(parameter_props(ui, &c, "U_inf").is_empty()));
        for x in ["U_inf", "36 km/h", "= 10 m/s", "Inlet: speed"] {
            assert!(t.iter().any(|s| s == x), "{x} not in {t:?}");
        }
        let t = painted(|ui| {
            let _ = parameter_props(ui, &c, "Ulow");
        });
        assert!(t.iter().any(|s| s.starts_with("nothing yet")), "{t:?}");
    }

    /// The setup's panels show a bound number as its expression: a boundary's, a vector's
    /// component on a line of its own, an automatic value of the physics.
    #[test]
    fn setup_panels_show_bound_numbers() {
        use crate::setuptree::SetupNode;
        let mut s = fluidcraft_api::Session::default();
        let mut run = |id: &str, p: serde_json::Value| fluidcraft_api::execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        let lifeboat = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
        run("template.apply", json!({ "inputs": lifeboat }));
        run("parameter.add", json!({"name": "h", "value": "1.5 m"}));
        run("parameter.add", json!({"name": "dt", "value": "2 ms"}));
        run("value.bind", json!({"node": "regions/Sea/Open sea", "field": "level", "expression": "${h}"}));
        run("value.bind", json!({"node": "bodies/Lifeboat", "field": "cg.2", "expression": "h - 0.3 m"}));
        run("value.bind", json!({"node": "physics/Water and air", "field": "time_step", "expression": "${dt}"}));
        let c = &s.case;
        let panel = |node: SetupNode| {
            painted(|ui| {
                let asked = crate::setupprops::show(ui, c, None, &node);
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for nothing");
            })
        };
        let t = panel(SetupNode::Boundary("Sea".into(), "Open sea".into()));
        assert!(t.iter().any(|x| x == "${h}") && t.iter().any(|x| x == "= 1.5 m"), "{t:?}");
        let t = panel(SetupNode::Body("Lifeboat".into()));
        assert!(t.iter().any(|x| x == "h - 0.3 m") && t.iter().any(|x| x == "= 1.2 m"), "{t:?}");
        assert!(["X", "Y", "Z"].iter().all(|a| t.iter().any(|x| x == a)), "a line for each component: {t:?}");
        let t = panel(SetupNode::Physics("Water and air".into()));
        assert!(t.iter().any(|x| x == "${dt}") && t.iter().any(|x| x == "= 0.002 s"), "{t:?}");
    }

    /// The panel of a solid shows the expressions that its heat and what it is made of follow, each in its own unit, though
    /// only the type beside the heat says that it is in watts.
    #[test]
    fn a_solids_panel_shows_what_its_heat_follows() {
        let mut s = fluidcraft_api::Session::default();
        let mut run = |id: &str, p: serde_json::Value| fluidcraft_api::execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        run("template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 3.0}}));
        run("parts.add", json!({"name": "Chip", "source": {"type": "box", "size": [0.04, 0.04, 0.01]}}));
        let chip = json!({"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper", "heat_source": {"type": "total", "value": 5.0}});
        run("solid.add", json!({ "solid": chip }));
        run("parameter.add", json!({"name": "Q", "value": "0.02 kW"}));
        run("value.bind", json!({"node": "solids/Chip", "field": "heat_source.value", "expression": "${Q}"}));
        run("value.bind", json!({"node": "solids/Chip", "field": "properties.value.conductivity", "expression": "2 * 150 W/(m·K)"}));
        let c = &s.case;
        let t = painted(|ui| {
            let asked = crate::setupprops::show(ui, c, None, &crate::setuptree::SetupNode::Solid("Chip".into()));
            assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for nothing");
        });
        for shown in ["${Q}", "= 20 W", "2 * 150 W/(m·K)", "= 300 W/(m·K)"] {
            assert!(t.iter().any(|x| x == shown), "no {shown}: {t:?}");
        }
        let fx = Fx::of(c, "solids/Chip");
        assert!(["properties.value.density", "properties.value.specific_heat"].iter().all(|f| fx.can_bind(f)));
    }

    /// The wind tunnel's inlet panel, which Studio shows once the tunnel's boundaries are its
    /// own objects, shows the tunnel's bound speed as the inlet's.
    #[test]
    fn the_inlet_panel_shows_the_bound_tunnel_speed() {
        let c = bound_case();
        let t = painted(|ui| {
            let asked = crate::setupprops::show(ui, &c, None, &crate::setuptree::SetupNode::Boundary("Tunnel".into(), "Inlet".into()));
            assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for nothing");
        });
        assert!(t.iter().any(|x| x == "${U_inf}") && t.iter().any(|x| x == "= 10 m/s"), "{t:?}");
    }

    #[test]
    fn fields_in_words() {
        assert_eq!(field_words("initial.velocity.0"), "starting velocity X");
        assert_eq!(field_words("rho"), "density");
        assert_eq!(field_words("time_step"), "time step");
    }

    #[test]
    fn a_node_knows_its_bound_numbers() {
        let mut c = case();
        c.bindings.push(fluidcraft_case::params::Binding { node: "tunnel".into(), field: "speed".into(), expression: "${U_inf}".into() });
        c.apply_bindings();
        // the wind tunnel's inlet speed is the tunnel's
        let fx = Fx::of(&c, "regions/Tunnel/Inlet");
        assert!(fx.is_bound("speed") && !fx.is_bound("direction.0"));
        assert!(fx.can_bind("direction.0") && !fx.can_bind("colour"));
        assert_eq!(fx.bound("speed").map(|b| b.value.clone()), Some(Ok(Quantity { si: 10.0, dim: Dim::VELOCITY })));
        assert_eq!(fx.check("${Ulow} * 2", Some(Dim::VELOCITY)), Ok(Quantity { si: 4.0, dim: Dim::VELOCITY }));
        assert!(fx.check("2 m", Some(Dim::VELOCITY)).unwrap_err().contains("a speed"));
        assert!(Fx::of(&c, "tunnel").is_bound("speed"));
    }

    #[test]
    fn a_narrow_panel_shows_the_whole_of_a_parameter() {
        let mut case = Case::default();
        case.parameters.add(Parameter::new("U_inf", "36 km/h"));
        case.parameters.add(Parameter {
            description: "the speed of the air far from the car, from the test plan".into(),
            ..Parameter::new("dynamic_pressure", "0.5 * 1.225 kg/m^3 * U_inf^2")
        });
        case.parameters.add(Parameter::new("wrong", "2 * nothing_by_this_name"));
        for name in ["U_inf", "dynamic_pressure", "wrong"] {
            let past = crate::app::past_the_edge(|ui| drop(parameter_props(ui, &case, name)));
            assert!(past.is_empty(), "{name}: {past:#?}");
        }
    }
}
