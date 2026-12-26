// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for solar loads (`bp.solar.*`): the energy equation the sun's heat goes into, a
//! sun below the horizon at the time set, the model's north the sun's compass direction is
//! laid on, the walls' solar absorptivity, and the solver that applies it.

use crate::{Facts, SolverKind};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The solar load of the physics the flow is in.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolarFacts {
    /// Physics name (tree node `physics/<name>/solar`).
    pub physics: String,
    /// The energy equation is on.
    pub energy: bool,
    /// The sun's elevation and azimuth at the time set, degrees (None when the settings are
    /// wrong).
    #[serde(default)]
    pub elevation: Option<f64>,
    #[serde(default)]
    pub azimuth: Option<f64>,
    /// The local date, clock time and place of a sun from the calendar.
    #[serde(default)]
    pub when: Option<String>,
    /// Sunrise and sunset that day, local clock time as hh:mm (None in the polar day or night,
    /// or for a sun given as a direction).
    #[serde(default)]
    pub sun_times: Option<(String, String)>,
    /// The sun comes from a date, a clock time and a place (not a direction given).
    pub calendar: bool,
    /// North is the default, +Y.
    pub default_north: bool,
    /// No-slip walls that take the sun with no absorptivity given (black, α = 1), by name.
    #[serde(default)]
    pub black_walls: Vec<String>,
    /// A transient run, whose sun moves on with its time.
    pub transient: bool,
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.solar else { return };
    let node = NodePath::new(&["physics", &x.physics, "solar"]);
    if f.solver == SolverKind::Lbm {
        v.push(
            Issue::warning(
                node,
                "the lattice Boltzmann method leaves the solar load out: the finite-volume method traces the sun over the walls and puts its heat into the energy equation",
            )
            .rule("bp.solar.ignored_by_lbm")
            .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}})),
        );
        return;
    }
    if !x.energy {
        v.push(
            Issue::warning(node.clone(), "the solar load heats the walls' air through the energy equation, which is off: the run shows where the sun falls (Solar heat flux, Sunlit) but warms nothing")
                .rule("bp.solar.needs_energy")
                .fix("Switch heat on", "energy.set", json!({"physics": x.physics, "energy": fluidcraft_case::thermal::Energy::at(293.15)})),
        );
    }
    if let Some(h) = x.elevation.filter(|h| *h <= 0.0) {
        let when = x
            .when
            .as_ref()
            .map(|w| format!(" on {w}"))
            .unwrap_or_default();
        let rise = match &x.sun_times {
            Some((up, down)) => format!(": the sun is up from {up} to {down} that day"),
            None if x.calendar => ": it does not rise that day (polar night)".into(),
            None => String::new(),
        };
        let what = if x.transient {
            "until it rises the run has no direct sun"
        } else {
            "the run has no direct sun, and the clear sky no diffuse light"
        };
        v.push(
            Issue::warning(node.clone(), format!("the sun is {:.1}° below the horizon{when}: {what}{rise}", -h))
                .rule("bp.solar.sun_below_horizon")
                .hint("set a clock time in daylight (solar.set), or check the date, the time zone and the longitude's sign (east positive)"),
        );
    }
    if x.calendar && x.default_north {
        let az = x
            .azimuth
            .map(|a| format!(" (now at azimuth {a:.0}°)"))
            .unwrap_or_default();
        v.push(
            Issue::info(node.clone(), format!("the sun's compass direction{az} is laid on the model with +Y as north: check that +Y points north in your model (buildings on a site plan seldom line up with it), or set north in the solar load"))
                .rule("bp.solar.north")
                .hint("north is a direction in the model's axes (solar.set north); only its horizontal part counts"),
        );
    }
    if !x.black_walls.is_empty() {
        let n = x.black_walls.len();
        let names = if n <= 4 {
            x.black_walls.join(", ")
        } else {
            format!("{} and {} more", x.black_walls[..3].join(", "), n - 3)
        };
        v.push(
            Issue::info(node, format!("{names} {} all the sun that reaches {} (solar absorptivity 1, the default): concrete absorbs about 0.6, red brick 0.63, white paint 0.26, black paint 0.98", if n == 1 { "absorbs" } else { "absorb" }, if n == 1 { "it" } else { "them" }))
                .rule("bp.solar.absorptivity")
                .hint("set each wall's solar absorptivity (boundary.solar), and the transmissivity of glazing"),
        );
    }
}
