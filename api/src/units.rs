// SPDX-License-Identifier: AGPL-3.0-or-later
//! Preferred units: `units.get` and `units.set`. The unit each kind of quantity is shown and typed
//! in (STAR-CCM+: Tools > Units; Fluent: Set Units) is a preference, not an edit of the case: no
//! undo step and no journal entry. A person's own choice lives with their Studio settings; with
//! `scope` "case" it is saved in the case, so a shared case opens in its author's units.
//! Everything stored, journaled and returned by other commands stays SI.

use crate::commands::{bad, ApiError, Output};
use crate::session::Session;
use fluidcraft_case::units::{self, Preferred, KINDS, PRESETS};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct UnitsSet {
    /// A preset to take as it is: "SI", "SI (mm, km/h, °C, kN)" or "US (ft, kn, °F, lbf, psi)".
    #[serde(default)]
    pub preset: Option<String>,
    /// The kind of quantity to change: length, speed, area, mass, temperature, force, pressure,
    /// volume flow, mass flow or angle. With `unit`.
    #[serde(default)]
    pub quantity: Option<String>,
    /// The unit to show `quantity` in ("km/h", "°C", "ft"), or "default" to show each field as it
    /// is (SI).
    #[serde(default)]
    pub unit: Option<String>,
    /// "user" (default): the person's own units, kept with their settings. "case": this case's
    /// own units, saved in the case (with `reset`, the case goes back to the person's).
    #[serde(default)]
    pub scope: Option<String>,
    /// Take the units of the scope back to SI (scope "case": remove the case's own units).
    #[serde(default)]
    pub reset: bool,
}

/// What `units.get` and `units.set` return.
fn describe(s: &Session) -> Value {
    let user = units::user();
    let case = s.case.units.clone();
    let active = case.clone().unwrap_or_else(|| user.clone());
    let rows: Vec<Value> = KINDS
        .iter()
        .map(|k| {
            let u = active.unit_for(k.dim);
            let shown = u.unwrap_or(k.si);
            json!({
                "quantity": k.name,
                "si_unit": k.si,
                "unit": u,
                "shown_in": shown,
                "example": k.example(shown),
                "choices": k.choices,
            })
        })
        .collect();
    json!({
        "in_force": if case.is_some() { "case" } else { "user" },
        "preset": active.preset_name(),
        "user": { "preset": user.preset_name(), "by_quantity": user.by_quantity },
        "case": case.as_ref().map(|c| json!({ "preset": c.preset_name(), "by_quantity": c.by_quantity })),
        "quantities": rows,
        "presets": PRESETS,
        "note": "Values are stored, journaled and returned in SI; the units here only change what Studio, report values, the words on what was changed between runs, a study's values and results, plots, pictures and the HTML report show, and what a bare number typed in a field means.",
    })
}

pub fn units_get(s: &mut Session, _: crate::commands::NoParams) -> Result<Output, ApiError> {
    Ok(describe(s).into())
}

pub fn units_set(s: &mut Session, p: UnitsSet) -> Result<Output, ApiError> {
    let case_scope = match p.scope.as_deref().map(str::trim) {
        None | Some("") | Some("user") => false,
        Some("case") => true,
        Some(o) => return Err(bad(format!("scope \"{o}\" is not user or case"))),
    };
    if p.quantity.is_some() != p.unit.is_some() {
        return Err(bad("give quantity and unit together (units.set {\"quantity\": \"speed\", \"unit\": \"km/h\"})"));
    }
    if !p.reset && p.preset.is_none() && p.quantity.is_none() {
        return Err(bad(format!("say what to set: a preset ({}), a quantity with its unit, or reset", PRESETS.join("; "))));
    }
    // the scope's units as they are now, changed by the preset and then the quantity
    let mut now = if case_scope { s.case.units.clone().unwrap_or_else(units::user) } else { units::user() };
    if p.reset {
        now = Preferred::default();
    }
    if let Some(name) = &p.preset {
        now = Preferred::preset(name).ok_or_else(|| bad(format!("no preset \"{name}\"; the presets are {}", PRESETS.join("; "))))?;
    }
    if let (Some(q), Some(u)) = (&p.quantity, &p.unit) {
        now.set(q, u).map_err(bad)?;
    }
    if case_scope {
        // reset alone takes the case's own units away
        s.case.units = if p.reset && p.preset.is_none() && p.quantity.is_none() { None } else { Some(now) };
        units::set_case_override(s.case.units.clone());
    } else {
        units::set_user(now);
    }
    Ok(describe(s).into())
}
