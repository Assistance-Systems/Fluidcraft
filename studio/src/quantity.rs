// SPDX-License-Identifier: AGPL-3.0-or-later
//! One number field for every panel ([`Num`]): a number shown in its unit, typed in that unit,
//! with any unit of the same kind ("60 km/h" where m/s is shown, "2 in" in metres), or as an
//! expression ("2 * 1.5 m", "${U_inf} * 1.2"). An expression of the parameters makes the number
//! follow them (ƒx, `value.bind`) where the number can. While you type, what the text comes to
//! shows beside it ("= 16.67 m/s"), or what is wrong with it in red, with the reason on hover ("a
//! length was typed, a speed is expected"); a wrong text stays in the box, red, until you put it
//! right or press Esc. Enter, Tab or a click elsewhere hands the value over; Esc puts the old one
//! back. A value outside the field's range is refused with the range in words, never clamped.
//! Dragging the unit beside the number fine-tunes it (hold Shift for finer steps); a click on the
//! number never changes it. (STAR-CCM+: a property value typed with its unit; Fluent: an input
//! field with units and expressions.)
//!
//! The setup panel ([`crate::setupprops`]), part placement, derived parts, mesh sizes and every
//! X, Y, Z row ([`crate::xyz`]) use it. [`drag_parser`] gives an old drag value the same typed
//! units.

use crate::expr_input::Fx;
use eframe::egui::{self, RichText};
use fluidcraft_case::params::{self, Values};
use fluidcraft_case::units::{self, mismatch, parse_unit, read_number, Dim, Quantity};

// ------------------------------------------------------------------ values in units

/// A typed value in SI units: a bare number is in `unit`; text may carry a unit of its own
/// ("14 t", "15°", "12 kn") of the same kind, or be an expression without parameters ("2 * 3 m").
pub fn parse_in(text: &str, unit: &str, dim: Dim) -> Result<f64, String> {
    match read(text, unit, dim, None) {
        Ok(Read::Value(v)) => Ok(v),
        Ok(Read::Expression { .. } | Read::Other(_)) => Err(format!("\"{}\" is not a value of its own", text.trim())),
        Err(e) => Err(e),
    }
}

/// An SI value as a number in `unit`, to six significant digits. A word that is no unit
/// ("iterations") shows the number as it is.
pub fn show_in(si: f64, unit: &str) -> String {
    sig6(units::from_si(si, unit).unwrap_or(si))
}

/// A number in `unit` as an SI value; a word that is no unit takes the number as it is.
pub fn si_of(v: f64, unit: &str) -> f64 {
    units::to_si(v, unit).unwrap_or(v)
}

/// An SI value as a number in `unit` ([`si_of`] backwards).
pub fn in_unit(si: f64, unit: &str) -> f64 {
    units::from_si(si, unit).unwrap_or(si)
}

/// A value in the SI unit `unit` to be read, in the preferred unit of its kind: "40 mm", "0.5 m²".
pub fn told(si: f64, unit: &str) -> String {
    let unit = units::shown_in(unit);
    format!("{} {unit}", show_in(si, unit))
}

/// The sides of a box, m, to be read in the preferred unit of length: "40 × 40 × 20 mm".
pub fn sides(m: [f64; 3]) -> String {
    let unit = units::shown_in("m");
    format!("{} {unit}", m.map(|v| show_in(v, unit)).join(" × "))
}

/// A point, m, to be read in the preferred unit of length: "X 40, Y 0, Z 20 mm".
pub fn point(m: [f64; 3]) -> String {
    let unit = units::shown_in("m");
    let [x, y, z] = m.map(|v| show_in(v, unit));
    format!("X {x}, Y {y}, Z {z} {unit}")
}

/// A number to six significant digits, without trailing zeros.
pub fn sig6(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    if !v.is_finite() {
        return format!("{v}");
    }
    let mag = v.abs().log10().floor() as i32;
    if !(-4..7).contains(&mag) {
        let s = format!("{v:.5e}");
        let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
        let m = if m.contains('.') { m.trim_end_matches('0').trim_end_matches('.') } else { m };
        return format!("{m}e{e}");
    }
    let dec = (5 - mag).max(0) as usize;
    let s = format!("{v:.dec$}");
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

/// The kind of value a field in `unit` holds: `dim`, or when that is a plain number the unit's
/// own kind ("W/m²" makes a heat flux), so a field declared without one still checks what is
/// typed.
pub fn kind_of(unit: &str, dim: Dim) -> Dim {
    if dim != Dim::NONE {
        return dim;
    }
    parse_unit(unit).map(|u| u.1).unwrap_or(Dim::NONE)
}

/// The unit a number of kind `dim` given in `unit` is shown in: the one preferred for its kind
/// (Settings > Units), else its own. A row that writes the unit itself, once for several fields,
/// writes this one.
pub fn shown_unit(unit: &str, dim: Dim) -> &str {
    units::preferred_for(kind_of(unit, dim)).unwrap_or(unit)
}

/// "= 16.67 m/s": an SI value in `unit`, for a preview.
pub fn preview(si: f64, unit: &str) -> String {
    match Quantity::format(si, unit) {
        Ok(t) => format!("= {t}"),
        Err(_) => format!("= {}", params::show(si)),
    }
}

/// What a text typed into a field comes to.
#[derive(Clone, Debug, PartialEq)]
pub enum Read {
    /// A value in SI units.
    Value(f64),
    /// An expression of the parameters to follow, and what it comes to now (SI).
    Expression { text: String, si: f64 },
    /// A value of the field's other kind ([`Num::or_kind`]).
    Other(Quantity),
}

/// What `text`, typed into a field shown in `unit` that holds values of kind `dim`, comes to:
/// a bare number in `unit`; a number with a unit of the same kind; an expression, whose plain
/// number is in `unit` too when it uses no parameter. With `values`, an expression of the
/// parameters is one to follow (its plain number is in SI, as bound values take it). Err: what
/// is wrong, in words.
pub fn read(text: &str, unit: &str, dim: Dim, values: Option<&Values>) -> Result<Read, String> {
    read_or(text, unit, dim, None, values)
}

fn read_or(text: &str, unit: &str, dim: Dim, or: Option<Dim>, values: Option<&Values>) -> Result<Read, String> {
    let t = text.trim();
    if t.is_empty() {
        return Err("type a number".into());
    }
    // a bare number: in the unit shown
    if is_plain(t) {
        return Ok(Read::Value(si_of(read_number(t)?, unit)));
    }
    // a number with its unit
    let quantity = Quantity::parse(t);
    if let Ok(q) = quantity {
        if q.dim == dim {
            return Ok(Read::Value(q.si));
        }
        if Some(q.dim) == or {
            return Ok(Read::Other(q));
        }
        return Err(mismatch(q.dim, dim, unit));
    }
    // "1,000 m": a comma that may be a thousands separator
    if let Err(e) = &quantity {
        if t.contains(',') && (e.contains("ambiguous") || e.contains("separator")) {
            return Err(e.clone());
        }
    }
    // an expression
    let refs = params::references(t);
    if !refs.is_empty() && values.is_none() {
        let r#in = if unit.trim().is_empty() { String::new() } else { format!(" in {}", unit.trim()) };
        return Err(if t.contains('$') { format!("this number cannot follow a parameter: type a value{in}") } else { format!("\"{t}\" is not a number: type a value{in}") });
    }
    let none = Values::of(&[]);
    let q = match values.unwrap_or(&none).eval(t) {
        Ok(q) => q,
        // "3 furlongs" says what is wrong with the unit, not that "furlongs" is no parameter
        Err(e) => {
            return Err(match quantity {
                Err(u) if u.contains("unknown unit") && !t.contains(['$', '(', '*', '+', '^']) => u,
                _ => e.to_string(),
            })
        }
    };
    if !refs.is_empty() {
        params::fits(q, Some(dim)).map_err(|e| format!("the expression {e}"))?;
        return Ok(Read::Expression { text: t.to_string(), si: q.si });
    }
    // a plain number ("2 * 3") is in the unit shown, as a bare one is
    if q.dim == Dim::NONE && !t.contains('%') {
        Ok(Read::Value(si_of(q.si, unit)))
    } else if q.dim == dim {
        Ok(Read::Value(q.si))
    } else if Some(q.dim) == or {
        Ok(Read::Other(q))
    } else {
        Err(mismatch(q.dim, dim, unit))
    }
}

/// A bare number, as typed: digits, a decimal mark, a sign, an exponent.
fn is_plain(t: &str) -> bool {
    t.chars().all(|c| c.is_ascii_digit() || matches!(c, '.' | ',' | '-' | '+' | 'e' | 'E')) && t.starts_with(|c: char| c.is_ascii_digit() || matches!(c, '.' | '-' | '+'))
}

// ------------------------------------------------------------------ ranges

/// The values a field takes, in SI units; a value outside is refused with the range in words.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Range {
    lo: f64,
    hi: f64,
    /// Whether `lo` itself is outside ("above 0").
    lo_open: bool,
}

impl Range {
    pub const ANY: Range = Range { lo: f64::NEG_INFINITY, hi: f64::INFINITY, lo_open: false };

    /// Above `lo`, not `lo` itself (a size above 0).
    pub fn above(lo: f64) -> Range {
        Range { lo, hi: f64::INFINITY, lo_open: true }
    }

    /// `lo` or more.
    pub fn at_least(lo: f64) -> Range {
        Range { lo, hi: f64::INFINITY, lo_open: false }
    }

    /// From `lo` to `hi`, both in.
    pub fn between(lo: f64, hi: f64) -> Range {
        Range { lo, hi, lo_open: false }
    }

    /// From above `lo` to `hi`.
    pub fn above_to(lo: f64, hi: f64) -> Range {
        Range { lo, hi, lo_open: true }
    }

    fn contains(&self, v: f64) -> bool {
        (if self.lo_open { v > self.lo } else { v >= self.lo }) && v <= self.hi
    }

    fn clamp(&self, v: f64) -> f64 {
        v.max(self.lo).min(self.hi)
    }

    /// Whether `si` is in the range; Err: the range in words, in `unit`.
    pub fn check(&self, si: f64, unit: &str) -> Result<(), String> {
        if self.contains(si) {
            return Ok(());
        }
        let w = |v: f64| match Quantity::format(v, unit) {
            Ok(t) => t,
            Err(_) => params::show(v),
        };
        let (lo, hi) = (self.lo.is_finite(), self.hi.is_finite());
        Err(match (lo, hi, self.lo_open) {
            (true, true, false) => format!("it must be from {} to {}", w(self.lo), w(self.hi)),
            (true, true, true) => format!("it must be above {} and at most {}", w(self.lo), w(self.hi)),
            (true, false, true) => format!("it must be above {}", w(self.lo)),
            (true, false, false) => format!("it must be {} or more", w(self.lo)),
            (false, true, _) => format!("it must be {} or less", w(self.hi)),
            (false, false, _) => "it must be a finite number".into(),
        })
    }
}

// ------------------------------------------------------------------ the field

/// What a field handed over.
#[derive(Clone, Debug, PartialEq)]
pub enum Typed {
    /// A new value, SI.
    Value(f64),
    /// An expression of the parameters for the number to follow (`value.bind`).
    Bind(String),
    /// A value of the field's other kind ([`Num::or_kind`]).
    Other(Quantity),
    /// Hand the number back to FluidCraft, which sets it by its rule again (`value.reset`).
    Reset,
    /// Keep the number FluidCraft chose as yours, so that it stops changing it (`value.set`).
    Keep,
    /// "Given as" in the right-click menu: the number is to be given another way than as a
    /// number ([`crate::given`]).
    Given(crate::given::Given),
}

/// The colour of "set by you".
pub const SET: egui::Color32 = egui::Color32::from_rgb(40, 110, 200);

/// Where a number comes from, as `value.list` says, written beside it: "Auto" (grey) when
/// FluidCraft sets it by its rule, "set by you" (blue, with Reset) when you did, with `explain`
/// (why it is what it is) on hover; right-click offers "Keep this value" or "Reset to automatic".
/// What was asked for, if anything.
pub fn source(ui: &mut egui::Ui, automatic: bool, explain: &str) -> Option<Typed> {
    source_with(ui, automatic, explain, true)
}

/// [`source`], for a value FluidCraft only suggests when `keep` is false (a stopping criterion's
/// tolerance): "Auto" while it is the suggestion, "set by you" with Reset once it is not. There
/// is nothing to keep as yours, so the menu of "Auto" is left out.
pub fn source_with(ui: &mut egui::Ui, automatic: bool, explain: &str, keep: bool) -> Option<Typed> {
    let text = if automatic { RichText::new("Auto").weak() } else { RichText::new("set by you").color(SET) };
    let r = ui.add(egui::Label::new(text).sense(egui::Sense::click())).on_hover_text(explain);
    let mut out = if keep || !automatic { source_menu(&r, automatic) } else { None };
    if !automatic && ui.small_button("Reset").on_hover_text("Hand it back to FluidCraft: it follows its rule again").clicked() {
        out = Some(Typed::Reset);
    }
    out
}

/// The right-click menu of a number that FluidCraft sets (`automatic`) or you did.
fn source_menu(r: &egui::Response, automatic: bool) -> Option<Typed> {
    field_menu(r, Some(automatic), Dim::NONE, "", None, None)
}

/// The right-click menu of a number: "Keep this value" or "Reset to automatic" for one FluidCraft
/// may set (`automatic`: Some), and "Show speeds in" with the units of its kind (`dim`), which
/// change the preferred units ([`crate::unitswindow`] runs the request as `units.set`). `unit` is
/// the one it is shown in now. `vary`: the number's node and field, for "Try several values…"
/// ([`crate::study`] opens the study with it).
fn field_menu(
    r: &egui::Response,
    automatic: Option<bool>,
    dim: Dim,
    unit: &str,
    given: Option<(crate::given::Given, &crate::given::Ways)>,
    vary: Option<&(String, String)>,
) -> Option<Typed> {
    let kind = units::kind_of_dim(dim);
    if automatic.is_none() && kind.is_none() && given.is_none() {
        return None;
    }
    let mut out = None;
    r.context_menu(|ui| {
        // how the number is given: a number, an expression, a function or a table in time
        if let Some((now, ways)) = given {
            if let Some(g) = crate::given::menu(ui, now, ways) {
                out = Some(Typed::Given(g));
                ui.close();
            }
        }
        if let Some(number) = vary {
            if ui.button("Try several values…").on_hover_text("A parameter study of this number: a run with each value, and how the answer goes with it").clicked() {
                ui.data_mut(|d| d.insert_temp(crate::study::asked_id(), number.clone()));
                ui.close();
            }
        }
        if let Some(automatic) = automatic {
            let (label, hover, t) = if automatic {
                ("Keep this value", "Make it yours: FluidCraft stops changing it", Typed::Keep)
            } else {
                ("Reset to automatic", "Hand it back to FluidCraft: it follows its rule again", Typed::Reset)
            };
            if ui.button(label).on_hover_text(hover).clicked() {
                out = Some(t);
                ui.close();
            }
        }
        if let Some(k) = kind {
            ui.menu_button(format!("Show {} in", k.plural), |ui| {
                for c in k.choices {
                    if ui.selectable_label(*c == unit, *c).clicked() {
                        ui.data_mut(|d| d.insert_temp(crate::unitswindow::asked_id(), (k.name.to_string(), c.to_string())));
                        ui.close();
                    }
                }
                ui.separator();
                if ui.button("Units…").on_hover_text("Settings > Units: a unit for every kind of quantity").clicked() {
                    ui.data_mut(|d| d.insert_temp(crate::unitswindow::asked_id(), ("window".to_string(), "open".to_string())));
                    ui.close();
                }
            });
        }
    });
    out
}

/// What a field did this frame.
pub struct Out {
    /// What was handed over (Enter, Tab, a click elsewhere, the end of a drag), if it changed.
    pub typed: Option<Typed>,
    /// What was wrong with a text handed over: it stays in the box, in red.
    pub error: Option<String>,
    /// It is being typed in or dragged.
    pub editing: bool,
}

/// A number field: see the module's description. Build it, then [`Num::show`] it.
pub struct Num<'a> {
    id: egui::Id,
    si: Option<f64>,
    unit: &'a str,
    dim: Dim,
    or: Option<Dim>,
    width: f32,
    /// As wide as its text, at least `width`.
    fit: bool,
    hint: &'a str,
    range: Range,
    whole: bool,
    drag: Option<f64>,
    prefix: Option<&'a str>,
    unit_label: bool,
    values: Option<&'a Values>,
    /// Set by FluidCraft (true) or by you, as `value.list` says ([`Num::source`]).
    automatic: Option<bool>,
    /// Whether the number can follow a table in time ("Given as" in its menu), or why not.
    table: Result<(), String>,
    /// The same of a function of the position and the time, and whether it follows one now.
    function: (Result<(), String>, bool),
    /// The node and the field of the case the number is, when a study can vary it.
    vary: Option<(String, String)>,
}

impl<'a> Num<'a> {
    /// The field `id` showing SI value `si` (None: empty, with the hint) in `unit`, holding
    /// values of kind `dim` (a plain number: the unit's own kind, see [`kind_of`]).
    pub fn new(id: egui::Id, si: Option<f64>, unit: &'a str, dim: Dim) -> Num<'a> {
        let (unit, dim) = (shown_unit(unit, dim), kind_of(unit, dim));
        Num {
            id,
            si,
            unit,
            dim,
            or: None,
            width: 80.0,
            fit: false,
            hint: "",
            range: Range::ANY,
            whole: false,
            drag: None,
            prefix: None,
            unit_label: true,
            values: None,
            automatic: None,
            table: Err(crate::given::NO_TABLE.to_string()),
            function: (Err(crate::given::NO_FUNCTION.to_string()), false),
            vary: None,
        }
    }

    pub fn width(mut self, w: f32) -> Self {
        self.width = w;
        self
    }

    /// As wide as the text in it needs, at least the width given (as a drag value is).
    pub fn fit(mut self) -> Self {
        self.fit = true;
        self
    }

    /// Grey text in the box while it is empty.
    pub fn hint(mut self, h: &'a str) -> Self {
        self.hint = h;
        self
    }

    pub fn range(mut self, r: Range) -> Self {
        self.range = r;
        self
    }

    /// Whole numbers only (a count).
    pub fn whole(mut self) -> Self {
        self.whole = true;
        self
    }

    /// Dragging the unit (or the prefix, without a unit) changes the value by `speed` in the
    /// unit shown per point the mouse moves; 0 picks a step from the value.
    pub fn drag(mut self, speed: f64) -> Self {
        self.drag = Some(speed);
        self
    }

    /// A label before the box, e.g. "X".
    pub fn prefix(mut self, p: &'a str) -> Self {
        self.prefix = Some(p);
        self
    }

    /// Without the unit after the box (the row shows it once for several boxes).
    pub fn no_unit(mut self) -> Self {
        self.unit_label = false;
        self
    }

    /// An expression of these parameters makes the number follow it ([`Typed::Bind`]).
    pub fn follows(mut self, values: Option<&'a Values>) -> Self {
        self.values = values;
        self
    }

    /// The number is set by FluidCraft (`automatic`) or by you, as `value.list` says: its
    /// right-click menu keeps it as yours ([`Typed::Keep`]) or hands it back ([`Typed::Reset`]),
    /// as the badge beside it does ([`source`]).
    pub fn source(mut self, automatic: bool) -> Self {
        self.automatic = Some(automatic);
        self
    }

    /// The number can follow a table in time (`Ok`), or `Err` says why not: "Given as" in its
    /// right-click menu offers Table (time) or greys it with the reason.
    pub fn table(mut self, can: Result<(), String>) -> Self {
        self.table = can;
        self
    }

    /// The number can follow a function of the position and the time (`Ok`), or `Err` says why not,
    /// for the same menu; `now`: it follows one, which its own row shows.
    pub fn function(mut self, can: Result<(), String>, now: bool) -> Self {
        self.function = (can, now);
        self
    }

    /// The number is `field` of tree node `node`: its right-click menu opens a parameter study of it.
    pub fn vary(mut self, node: &str, field: &str) -> Self {
        self.vary = Some((node.to_string(), field.to_string()));
        self
    }

    /// Values of kind `dim` are taken too, as [`Typed::Other`] (a mesh size shown as a share of
    /// the base size also takes a length).
    pub fn or_kind(mut self, dim: Dim) -> Self {
        self.or = Some(dim);
        self
    }

    /// An SI value as the box shows it.
    fn text_of(&self, si: f64) -> String {
        if self.whole {
            format!("{}", in_unit(si, self.unit).round())
        } else {
            show_in(si, self.unit)
        }
    }

    /// What `text` comes to, range and whole numbers checked.
    pub fn check(&self, text: &str) -> Result<Read, String> {
        let r = read_or(text, self.unit, self.dim, self.or, self.values)?;
        let si = match &r {
            Read::Value(v) | Read::Expression { si: v, .. } => *v,
            Read::Other(_) => return Ok(r),
        };
        let v = in_unit(si, self.unit);
        if self.whole && (v - v.round()).abs() > 1e-9 {
            return Err("it must be a whole number".into());
        }
        self.range.check(si, self.unit)?;
        Ok(r)
    }

    /// The step a drag of one point makes now, in the unit shown (Shift: a tenth of it).
    fn step(&self, ui: &egui::Ui) -> f64 {
        let v = self.si.map(|v| in_unit(v, self.unit)).unwrap_or(0.0);
        let base = match self.drag {
            Some(s) if s > 0.0 => s,
            _ if self.whole => 0.1,
            _ if v != 0.0 && v.is_finite() => 10f64.powi(v.abs().log10().floor() as i32 - 2),
            _ => 0.01,
        };
        if ui.input(|i| i.modifiers.shift) {
            base * 0.1
        } else {
            base
        }
    }

    /// A dragged number `raw` (in the unit shown) on the steps of `step`, within the range.
    fn snap(&self, raw: f64, step: f64) -> f64 {
        let decimals = (-step.log10().floor()).clamp(0.0, 12.0) as i32;
        let p = 10f64.powi(decimals);
        let mut v = (raw * p).round() / p;
        if self.whole {
            v = v.round();
        }
        let si = self.range.clamp(si_of(v, self.unit));
        if self.range.contains(si) {
            in_unit(si, self.unit)
        } else {
            // the open end of a range ("above 0"): a step inside it
            in_unit(self.range.lo, self.unit) + step
        }
    }

    pub fn show(self, ui: &mut egui::Ui) -> Out {
        let id = self.id;
        let kept_id = id.with("kept");
        let drag_id = id.with("drag");
        let shown = self.si.map(|v| self.text_of(v)).unwrap_or_default();
        let step = self.step(ui);
        // the text being typed, or one kept because it was wrong, or the number being dragged
        let typing = ui.data(|d| d.get_temp::<String>(id));
        let kept = ui.data(|d| d.get_temp::<String>(kept_id));
        let dragged = ui.data(|d| d.get_temp::<f64>(drag_id)).map(|raw| self.snap(raw, step));
        let mut buf = match (dragged, typing, kept) {
            (Some(v), ..) => self.text_of(si_of(v, self.unit)),
            (None, Some(t), _) | (None, None, Some(t)) => t,
            (None, None, None) => shown.clone(),
        };
        let now = (dragged.is_none() && buf.trim() != shown.trim()).then(|| self.check(&buf));
        let red = matches!(now, Some(Err(_)));
        let mut out = None;
        let mut editing = dragged.is_some();

        // the prefix, which is the drag handle when there is no unit after the box
        let unit_after = self.unit_label && !self.unit.is_empty();
        let as_wide_as = |ui: &egui::Ui, text: &str| {
            let font = egui::TextStyle::Body.resolve(ui.style());
            // with the room a text box keeps on both sides of its text, and that of the cursor
            ui.fonts_mut(|f| f.layout_no_wrap(text.to_string(), font, egui::Color32::PLACEHOLDER).size().x) + 2.0 * ui.spacing().button_padding.x + 2.0
        };
        let width = if self.fit {
            as_wide_as(ui, &buf).max(self.width)
        } else if shown.is_empty() && !self.hint.is_empty() {
            // with no value, the whole of what the box says instead
            as_wide_as(ui, self.hint).min(crate::app::room(ui)).max(self.width)
        } else {
            self.width
        };
        if let Some(p) = self.prefix {
            crate::app::keep_together(ui, width + 32.0);
            let handle = !unit_after && self.drag.is_some() && ui.is_enabled();
            let r = ui.add(egui::Label::new(RichText::new(p).weak()).sense(if handle { egui::Sense::drag() } else { egui::Sense::hover() }));
            let r = match axis_tip(p) {
                Some(t) => r.on_hover_text(t),
                None => r,
            };
            if handle {
                out = self.dragging(ui, &r, drag_id, step).or(out);
                editing |= r.dragged();
            }
        }
        let mut te = egui::TextEdit::singleline(&mut buf).id(id).desired_width(width).hint_text(self.hint);
        if red {
            te = te.text_color(crate::preflight::ERR);
        }
        let r = ui.add(te);
        crate::defaultact::offer(ui, &r);
        let expression = if self.values.is_some() { Ok(()) } else { Err("this number cannot follow parameters: it has no ƒx button".to_string()) };
        let ways = crate::given::Ways { expression, function: self.function.0.clone(), table: self.table.clone() };
        let given = if self.function.1 { crate::given::Given::Function } else { crate::given::Given::Number };
        if let Some(asked) = field_menu(&r, self.automatic, self.dim, self.unit, Some((given, &ways)), self.vary.as_ref()) {
            out = Some(asked);
        }
        let r = match &now {
            Some(Err(e)) => r.on_hover_text(e),
            Some(Ok(Read::Value(v))) if !is_plain(buf.trim()) => r.on_hover_text(preview(*v, self.unit)),
            Some(Ok(Read::Expression { si, .. })) => r.on_hover_text(format!("{} (follows the parameters)", preview(*si, self.unit))),
            Some(Ok(Read::Other(q))) => r.on_hover_text(format!("= {}", params::format(*q))),
            _ => r,
        };
        // the unit, which is the drag handle
        if unit_after {
            let handle = self.drag.is_some() && ui.is_enabled();
            let u = ui.add(egui::Label::new(RichText::new(self.unit).weak()).sense(if handle { egui::Sense::drag() } else { egui::Sense::hover() }));
            if handle {
                let u = u.on_hover_text("Drag to change the number (Shift: finer)");
                out = self.dragging(ui, &u, drag_id, step).or(out);
                editing |= u.dragged();
            }
        }
        // what the text comes to, while typing something other than a bare number
        if r.has_focus() {
            match &now {
                Some(Ok(Read::Value(v))) if !is_plain(buf.trim()) => {
                    ui.weak(preview(*v, self.unit));
                }
                Some(Ok(Read::Expression { si, .. })) => {
                    ui.weak(preview(*si, self.unit));
                }
                Some(Ok(Read::Other(q))) => {
                    ui.weak(format!("= {}", params::format(*q)));
                }
                _ => {}
            }
        }
        let mut error = None;
        if r.has_focus() {
            ui.data_mut(|d| d.insert_temp(id, buf));
            editing = true;
        } else {
            ui.data_mut(|d| d.remove::<String>(id));
            if r.lost_focus() {
                let esc = ui.input(|i| i.key_pressed(egui::Key::Escape));
                if esc || buf.trim() == shown.trim() {
                    ui.data_mut(|d| d.remove::<String>(kept_id));
                } else {
                    match self.check(&buf) {
                        Ok(read) => {
                            ui.data_mut(|d| d.remove::<String>(kept_id));
                            out = match read {
                                Read::Value(v) => self.changed(v).then_some(Typed::Value(v)),
                                Read::Expression { text, .. } => Some(Typed::Bind(text)),
                                Read::Other(q) => Some(Typed::Other(q)),
                            };
                        }
                        // kept, in red, to be put right (or Esc)
                        Err(e) => {
                            ui.data_mut(|d| d.insert_temp(kept_id, buf.trim().to_string()));
                            error = Some(e);
                        }
                    }
                }
            }
        }
        Out { typed: out, error, editing }
    }

    /// Whether `v` differs from the value shown.
    fn changed(&self, v: f64) -> bool {
        match self.si {
            Some(old) => (v - old).abs() > 1e-12 * old.abs().max(1e-300),
            None => true,
        }
    }

    /// A drag on `handle`: the number moves with the mouse by `step` a point, and is handed over
    /// when the mouse is let go. The number as dragged, without its steps, lives in egui's memory.
    fn dragging(&self, ui: &egui::Ui, handle: &egui::Response, drag_id: egui::Id, step: f64) -> Option<Typed> {
        if handle.drag_started() {
            let si = self.si?;
            ui.data_mut(|d| {
                d.insert_temp(drag_id, in_unit(si, self.unit));
                // a text being typed or kept goes: the drag sets the number
                d.remove::<String>(self.id.with("kept"));
            });
        }
        let mut raw = ui.data(|d| d.get_temp::<f64>(drag_id))?;
        if handle.dragged() {
            raw += f64::from(handle.drag_delta().x) * step;
            ui.data_mut(|d| d.insert_temp(drag_id, raw));
        }
        if handle.drag_stopped() {
            ui.data_mut(|d| d.remove::<f64>(drag_id));
            let si = si_of(self.snap(raw, step), self.unit);
            return (self.changed(si) && self.range.contains(si)).then_some(Typed::Value(si));
        }
        None
    }
}

/// What the X, Y and Z before a number mean.
fn axis_tip(prefix: &str) -> Option<&'static str> {
    match prefix {
        "X" => Some("X: along the case's X axis (the flow goes along +X in a new wind tunnel)"),
        "Y" => Some("Y: along the case's Y axis, across the flow"),
        "Z" => Some("Z: along the case's Z axis, across the flow (the axis of gravity in the usual set-up)"),
        _ => None,
    }
}

/// A number of node field `field` that may follow an expression of the parameters (ƒx): the
/// expression box when it does (with its value in `unit`), else the field built by `num`,
/// followed by the ƒx button. An expression typed into the field binds it. Commands (bind,
/// unbind) go to `out`; the new value typed is returned.
pub fn with_fx<'a>(ui: &mut egui::Ui, fx: Option<&'a Fx>, field: &str, unit: &str, out: &mut Vec<crate::tree::Command>, num: impl FnOnce(Option<&'a Values>) -> Num<'a>) -> Option<Out> {
    let Some(fx) = fx.filter(|f| f.can_bind(field)) else {
        return Some(num(None).show(ui));
    };
    if fx.active(ui, field) {
        fx.expression_in(ui, field, Some(unit), out);
        return None;
    }
    let mut o = num(Some(fx.values())).vary(fx.node(), field).show(ui);
    if let Some(Typed::Bind(e)) = &o.typed {
        out.push(fx.bind(field, e));
        o.typed = None;
    }
    // Given as > Expression: the expression box takes the number's place
    if let Some(Typed::Given(crate::given::Given::Expression)) = &o.typed {
        if fx.function(field).1 {
            out.push(crate::given::set_function(fx.node(), field, None));
        }
        fx.open(ui, field, true);
        o.typed = None;
    }
    fx.button(ui, field);
    Some(o)
}

/// A parser for an egui drag value shown in `unit` (its suffix) that holds values of kind `dim`:
/// a bare number is in the unit shown, a number with a unit of the same kind is converted ("2 in"
/// in a field in metres), anything else is no number. The quick way to typed units where a drag
/// value stays (STAR-CCM+ and Fluent take typed units in every field).
pub fn drag_parser(unit: &str, dim: Dim) -> impl Fn(&str) -> Option<f64> + 'static {
    let unit = unit.trim().to_string();
    let dim = kind_of(&unit, dim);
    move |t: &str| match read(t, &unit, dim, None) {
        Ok(Read::Value(si)) => units::from_si(si, &unit).ok(),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::params::Parameter;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9 * b.abs().max(1.0)
    }

    fn value(text: &str, unit: &str, dim: Dim) -> f64 {
        match read(text, unit, dim, None) {
            Ok(Read::Value(v)) => v,
            other => panic!("{text}: {other:?}"),
        }
    }

    #[test]
    fn values_are_typed_and_shown_in_their_unit() {
        let deg = std::f64::consts::PI / 180.0;
        assert!((parse_in("35", "°", Dim::ANGLE).unwrap() - 35.0 * deg).abs() < 1e-12, "a bare number is in the unit shown");
        assert_eq!(parse_in("14 t", "kg", Dim::MASS).unwrap(), 14000.0, "or in a unit of its own");
        assert!((parse_in("10 kn", "m/s", Dim::VELOCITY).unwrap() - 5.144444).abs() < 1e-5);
        assert_eq!(parse_in("2,5", "m", Dim::LENGTH).unwrap(), 2.5);
        assert!(parse_in("3 m", "kg", Dim::MASS).is_err(), "a length is not a mass");
        assert!(parse_in("", "m", Dim::LENGTH).is_err());
        assert_eq!(parse_in("abc", "m", Dim::LENGTH).unwrap_err(), "\"abc\" is not a number: type a value in m");
        assert!(close(parse_in("20", "°C", Dim::TEMPERATURE).unwrap(), 293.15));
        assert!(close(parse_in("68 °F", "°C", Dim::TEMPERATURE).unwrap(), 293.15));
        assert_eq!(show_in(35.0 * deg, "°"), "35");
        assert_eq!(show_in(1.8e-5, "Pa·s"), "1.8e-5");
        assert_eq!(show_in(-9.80665, "m/s²"), "-9.80665");
        assert_eq!(show_in(14000.0, "kg"), "14000");
        assert_eq!(show_in(0.07, ""), "0.07");
        assert_eq!(show_in(0.0, "m"), "0");
        assert_eq!(show_in(293.15, "°C"), "20");
        // what is shown reads back as the same value
        for (v, u, d) in [(1.0e-5, "m²/s", Dim::KINEMATIC_VISCOSITY), (0.123456789, "m", Dim::LENGTH), (1027.3, "kg/m³", Dim::DENSITY), (0.61, "°", Dim::ANGLE), (14000.0, "kg", Dim::MASS), (300.0, "°C", Dim::TEMPERATURE)] {
            let back = parse_in(&show_in(v, u), u, d).unwrap();
            assert!((back - v).abs() < 1e-5 * v.abs(), "{v} {u} → {back}");
        }
    }

    /// The units Studio shows can be typed back, the fields declared without a kind get the
    /// kind of their unit, and the reason for a refusal is in words.
    #[test]
    fn units_shown_are_units_typed() {
        assert!(close(value("1.005 kJ/(kg·K)", "J/(kg·K)", kind_of("J/(kg·K)", Dim::NONE)), 1005.0));
        assert!(close(value("1005", "J/(kg·K)", kind_of("J/(kg·K)", Dim::NONE)), 1005.0));
        assert!(close(value("0.5 kW/m²", "W/m²", kind_of("W/m²", Dim::NONE)), 500.0));
        assert!(close(value("28.97 g/mol", "kg/mol", kind_of("kg/mol", Dim::NONE)), 0.02897));
        assert!(close(value("120", "rpm", kind_of("rpm", Dim::NONE)), 4.0 * std::f64::consts::PI));
        assert_eq!(kind_of("iterations", Dim::NONE), Dim::NONE, "a word that is no unit");
        let e = read("3 m", "m/s", Dim::VELOCITY, None).unwrap_err();
        assert_eq!(e, "a length was typed, a speed is expected (in m/s)");
        let e = read("12 m/s", "J/(kg·K)", kind_of("J/(kg·K)", Dim::NONE), None).unwrap_err();
        assert!(e.contains("a specific heat is expected"), "{e}");
        assert!(read("1,000", "m", Dim::LENGTH, None).unwrap_err().contains("type 1000, or 1,0 for 1"));
        assert!(read("1,000 m", "m", Dim::LENGTH, None).unwrap_err().contains("ambiguous"));
        assert!(read("3 furlongs", "m", Dim::LENGTH, None).unwrap_err().contains("unknown unit"));
    }

    #[test]
    fn expressions_are_values_or_follow_parameters() {
        // without parameters: a value, its plain number in the unit shown
        assert!(close(value("2 * 1.5 m", "mm", Dim::LENGTH), 3.0));
        assert!(close(value("2 * 3", "mm", Dim::LENGTH), 0.006));
        assert!(close(value("60 km/h / 2", "m/s", Dim::VELOCITY), 60.0 / 7.2));
        let values = Values::of(&[Parameter::new("U_inf", "36 km/h"), Parameter::new("L", "2 m")]);
        match read("${U_inf} * 1.2", "kn", Dim::VELOCITY, Some(&values)) {
            Ok(Read::Expression { text, si }) => assert!(text == "${U_inf} * 1.2" && close(si, 12.0)),
            other => panic!("{other:?}"),
        }
        let e = read("${L}", "m/s", Dim::VELOCITY, Some(&values)).unwrap_err();
        assert!(e.contains("a length") && e.contains("a speed"), "{e}");
        let e = read("${U_inf}", "m/s", Dim::VELOCITY, None).unwrap_err();
        assert!(e.contains("cannot follow a parameter"), "{e}");
        assert!(read("${Nope} * 2", "m", Dim::LENGTH, Some(&values)).is_err());
        assert_eq!(preview(16.666666, "m/s"), "= 16.67 m/s");
        assert_eq!(preview(10.0, "km/h"), "= 36 km/h");
    }

    /// The badge beside a number says where it comes from; its Reset button and its right-click
    /// menu hand the number back to FluidCraft, or keep FluidCraft's value as yours.
    #[test]
    fn the_badge_resets_or_keeps_a_value() {
        use egui::{Event, PointerButton};
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 300.0));
        // one frame with `events`: what the badge asked for, and the middle of each text drawn
        let frame = |automatic: bool, events: Vec<Event>| {
            let mut asked = None;
            let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| {
                ui.horizontal(|ui| asked = source(ui, automatic, "why"));
            });
            fn walk(s: &egui::Shape, out: &mut Vec<(String, egui::Pos2)>) {
                match s {
                    egui::Shape::Text(t) => out.push((t.galley.text().to_string(), t.pos + t.galley.rect.center().to_vec2())),
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                    _ => {}
                }
            }
            let mut at = vec![];
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut at));
            out.drop_without_applying_deltas();
            (asked, at)
        };
        let find = |at: &[(String, egui::Pos2)], text: &str| at.iter().find(|(t, _)| t == text).unwrap_or_else(|| panic!("no {text} in {at:?}")).1;
        let press = |pos, button, pressed| vec![Event::PointerMoved(pos), Event::PointerButton { pos, button, pressed, modifiers: Default::default() }];
        // set by you: Reset
        let (_, at) = frame(false, vec![]);
        let reset = find(&at, "Reset");
        frame(false, press(reset, PointerButton::Primary, true));
        assert_eq!(frame(false, press(reset, PointerButton::Primary, false)).0, Some(Typed::Reset));
        // FluidCraft's: right-click, then "Keep this value"
        let (_, at) = frame(true, vec![]);
        let auto = find(&at, "Auto");
        frame(true, press(auto, PointerButton::Secondary, true));
        frame(true, press(auto, PointerButton::Secondary, false));
        let (_, at) = frame(true, vec![]);
        let keep = find(&at, "Keep this value");
        frame(true, press(keep, PointerButton::Primary, true));
        assert_eq!(frame(true, press(keep, PointerButton::Primary, false)).0, Some(Typed::Keep));
    }

    /// A box that fits its number shows the whole of it, and an empty one the whole of its hint.
    #[test]
    fn a_box_shows_the_whole_of_its_number_and_of_its_hint() {
        for (si, hint, text) in [(Some(-12.3456), "", "-12.3456"), (None, "none: the speed above", "none: the speed above")] {
            let ctx = egui::Context::default();
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 300.0))), ..Default::default() };
            let out = ctx.run_ui(input, |ui| {
                let n = Num::new(egui::Id::unique("n"), si, "m", Dim::LENGTH).width(48.0).hint(hint);
                if si.is_some() { n.fit() } else { n }.show(ui);
            });
            fn whole(s: &egui::Shape, clip: egui::Rect, text: &str) -> bool {
                match s {
                    egui::Shape::Text(t) => t.galley.text() == text && !t.galley.elided && t.pos.x + t.galley.rect.max.x <= clip.max.x,
                    egui::Shape::Vec(v) => v.iter().any(|s| whole(s, clip, text)),
                    _ => false,
                }
            }
            assert!(out.shapes.iter().any(|s| whole(&s.shape, s.clip_rect, text)), "\"{text}\" is cut off");
            out.drop_without_applying_deltas();
        }
    }

    #[test]
    fn ranges_are_said_in_words() {
        assert_eq!(Range::above(0.0).check(0.0, "m").unwrap_err(), "it must be above 0 m");
        assert_eq!(Range::between(1.05, 2.0).check(3.0, "").unwrap_err(), "it must be from 1.05 to 2");
        assert_eq!(Range::at_least(1.0).check(0.5, "").unwrap_err(), "it must be 1 or more");
        assert!(Range::between(0.0, 1.0).check(0.5, "").is_ok());
        assert_eq!(Range::above(0.0).check(-0.001, "mm").unwrap_err(), "it must be above 0 mm");
        let n = Num::new(egui::Id::unique("n"), Some(5.0), "", Dim::NONE).whole().range(Range::between(2.0, 200.0));
        assert_eq!(n.check("2.5").unwrap_err(), "it must be a whole number");
        assert_eq!(n.check("201").unwrap_err(), "it must be from 2 to 200");
        assert_eq!(n.check("20"), Ok(Read::Value(20.0)));
    }

    #[test]
    fn drag_values_take_typed_units() {
        let p = drag_parser(" m", Dim::LENGTH);
        assert!(close(p("2 in").unwrap(), 0.0508));
        assert_eq!(p("3"), Some(3.0), "a bare number is in the unit shown");
        assert_eq!(p("3 s"), None);
        let min = drag_parser("min", Dim::TIME);
        assert!(close(min("90 s").unwrap(), 1.5));
        let rho = drag_parser("kg/m³", Dim::DENSITY);
        assert!(close(rho("0.8 kg/m3").unwrap(), 0.8));
        assert!(close(rho("1 g/cm^3").unwrap(), 1000.0));
    }

    /// The field on screen: a typed value is handed over when the box loses the keyboard; a
    /// wrong one stays red with the reason, and Esc puts the old value back.
    #[test]
    fn the_field_hands_over_what_was_typed() {
        let ctx = egui::Context::default();
        let id = egui::Id::unique("speed");
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 200.0));
        let frame = |events: Vec<egui::Event>| {
            let mut got = None;
            let out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| {
                ui.horizontal(|ui| {
                    let o = Num::new(id, Some(10.0), "m/s", Dim::VELOCITY).width(90.0).range(Range::above(0.0)).show(ui);
                    got = Some((o.typed, o.error));
                });
            });
            out.drop_without_applying_deltas();
            got.unwrap()
        };
        let type_in = |text: &str| {
            frame(vec![]);
            ctx.memory_mut(|m| m.request_focus(id));
            frame(vec![]);
            ctx.data_mut(|d| d.insert_temp(id, text.to_string()));
            assert_eq!(frame(vec![]), (None, None), "nothing is handed over while typing");
            ctx.memory_mut(|m| m.surrender_focus(id));
            frame(vec![])
        };
        let (typed, error) = type_in("36 km/h");
        assert_eq!(typed, None, "36 km/h is the value it has");
        assert!(error.is_none());
        let (typed, _) = type_in("72 km/h");
        assert!(matches!(typed, Some(Typed::Value(v)) if close(v, 20.0)), "{typed:?}");
        let (typed, error) = type_in("-3");
        assert_eq!((typed, error.as_deref()), (None, Some("it must be above 0 m/s")), "refused, not clamped");
        assert_eq!(ctx.data(|d| d.get_temp::<String>(id.with("kept"))).as_deref(), Some("-3"), "kept to be put right");
        let (typed, error) = type_in("3 m");
        assert_eq!((typed, error.as_deref()), (None, Some("a length was typed, a speed is expected (in m/s)")));
    }

    #[test]
    fn a_field_takes_the_preferred_unit_of_its_kind() {
        // forces are the kind no other test here shows; the units are the process's, so put them back
        struct Back;
        impl Drop for Back {
            fn drop(&mut self) {
                units::set_user(Default::default());
            }
        }
        let _back = Back;
        let mut p = units::Preferred::default();
        p.set("force", "lbf").unwrap();
        units::set_user(p);
        let n = Num::new(egui::Id::unique("force"), Some(4.4482216152605), "N", Dim::FORCE);
        assert_eq!(n.unit, "lbf");
        assert_eq!(n.text_of(4.4482216152605), "1");
        // a bare number is in the unit shown, a number with a unit of its own is what it says
        assert!(matches!(n.check("2"), Ok(Read::Value(v)) if close(v, 8.8964432305210)), "{:?}", n.check("2"));
        assert!(matches!(n.check("3 N"), Ok(Read::Value(v)) if close(v, 3.0)));
        assert!(n.check("3 m").is_err());
        // a kind with no choice, or a plain number, keeps the field's own unit
        assert_eq!(Num::new(egui::Id::unique("t"), Some(1.0), "s", Dim::TIME).unit, "s");
        assert_eq!(Num::new(egui::Id::unique("c"), Some(1.0), "", Dim::NONE).unit, "");
    }
}
