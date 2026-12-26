// SPDX-License-Identifier: AGPL-3.0-or-later
//! The report a stopping criterion watches, as the numbers of the criterion need it: a limit is
//! typed in any unit of the report ("80 °C"), a change has the report's own unit after it, and a
//! relative change of a temperature is a share of how far it has gone from the one the flow starts
//! at.

use crate::expr_input::Fx;
use crate::quantity::{with_fx, Num, Typed};
use crate::tree::Command;
use eframe::egui;
use fluidcraft::case::{Case, Named};
use fluidcraft_case::units::{parse_unit, Dim};

#[derive(Default)]
pub struct Watched {
    pub name: String,
    /// The SI unit of its values.
    unit: String,
    /// Its values are temperatures, not differences of them: in °C they have a zero of their own.
    temperature: bool,
    /// What a relative change of it is a share of when that is not its value ([`Case::share_of`]).
    share: &'static str,
}

impl Watched {
    /// Every report of `case`.
    pub fn all(case: &Case) -> Vec<Watched> {
        let one = |r: &fluidcraft::case::Report| Watched {
            name: r.name().to_string(),
            unit: r.unit().into_owned(),
            temperature: fluidcraft::reports::gives_temperatures(&case.reports.0, r),
            share: case.share_of(&r.name),
        };
        case.reports.iter().map(one).collect()
    }

    /// What goes after a change of the report: " N", nothing for a plain number.
    pub fn suffix(&self) -> String {
        if self.unit.is_empty() {
            String::new()
        } else {
            format!(" {}", self.unit)
        }
    }

    /// The box that makes a change a share of the report's value, or of how far a temperature has
    /// gone.
    pub fn relative(&self, ui: &mut egui::Ui, relative: &mut bool) {
        if self.share.is_empty() {
            ui.checkbox(relative, "relative to mean");
        } else {
            ui.checkbox(relative, "relative to its change").on_hover_text("A share of how far the temperature has gone from the one the flow starts at: 1 % of 40 K is 0.4 K");
        }
    }

    /// The value of the report that stops the run, number "value" of the criterion.
    pub fn limit(&self, ui: &mut egui::Ui, fx: &Fx, value: &mut f64, out: &mut Vec<Command>) {
        let dim = parse_unit(&self.unit).map_or(Dim::NONE, |u| u.1);
        if dim == Dim::TEMPERATURE && !self.temperature {
            // (a difference of temperatures is as many kelvin whatever unit you prefer)
            fx.number(ui, "value", out, |ui| {
                ui.add(egui::DragValue::new(value).speed(1e-3).custom_formatter(|v, _| crate::app::fmt_num(v)).suffix(self.suffix()));
            });
            return;
        }
        let id = egui::Id::unique(("criterion limit", &self.name));
        let o = with_fx(ui, Some(fx), "value", &self.unit, out, |values| Num::new(id, Some(*value), &self.unit, dim).follows(values).drag(0.0).width(56.0).fit());
        if let Some(Typed::Value(v)) = o.and_then(|o| o.typed) {
            *value = v;
        }
    }
}
