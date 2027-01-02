// SPDX-License-Identifier: AGPL-3.0-or-later
//! The report as data. The command layer fills it from the case and the run; [`crate::html`]
//! renders it. Every number carries where it came from, so a reader can trace it.

use serde::{Deserialize, Serialize};

/// Language of the report's own words (headings, notes). Names the user gave stay as typed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Lang {
    #[default]
    En,
    /// Norwegian (bokmål).
    Nb,
}

/// How much the results can be trusted, shown as a badge at the top of the report.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Fidelity {
    /// A rough answer: a coarse mesh, or a run that did not get to its answer. Trends only.
    #[default]
    Preview,
    /// Converged on a reasonable mesh, single case, no uncertainty estimate: "Not verified" on the
    /// page (Draft is the name of a run's fidelity).
    Draft,
    /// Runs on three meshes give the numerical uncertainty, stated for the main values.
    Verified,
}

/// Where a setting's value comes from: the contract type of `fluidcraft-case`, so a solver's
/// [`Resolved`] values go into the report unchanged.
pub use fluidcraft_case::{Input, Resolved, Source};

/// Sources in the forms the report uses.
pub mod source {
    use super::{Input, Source};

    /// Typed or picked by the user.
    pub fn user() -> Source {
        Source::User
    }

    /// FluidCraft's built-in default, untouched by the user (the contract's form of a default:
    /// an automatic value with the rule `default`).
    pub fn default() -> Source {
        Source::Auto { rule: "default".into(), formula: "built-in default".into(), inputs: vec![] }
    }

    /// Computed by rule `rule` (a stable id such as `lbm.time_step`), described by `formula`
    /// in plain words, from `inputs`.
    pub fn auto(rule: &str, formula: impl Into<String>, inputs: &[(&str, String)]) -> Source {
        Source::Auto { rule: rule.into(), formula: formula.into(), inputs: inputs.iter().map(|(k, v)| Input::new(*k, v)).collect() }
    }

    /// True for the built-in default.
    pub fn is_default(s: &Source) -> bool {
        matches!(s, Source::Auto { rule, .. } if rule == "default")
    }
}

/// One resolved setting of the case: physics, mesh or numerics.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Setting {
    /// Section it is listed under, such as "Physics", "Mesh", "Solver", "Run".
    pub group: String,
    pub name: String,
    /// The value as shown (already formatted), where it came from, and whether it is locked.
    pub value: Resolved<String>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub unit: String,
    /// One line on what the setting does.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub help: String,
}

impl Setting {
    /// A setting from its shown value and source; user values are locked.
    pub fn new(group: &str, name: &str, value: impl Into<String>, unit: &str, source: Source) -> Setting {
        let locked = source == Source::User;
        Setting { group: group.into(), name: name.into(), value: Resolved { value: value.into(), source, locked }, unit: unit.into(), help: String::new() }
    }

    /// A setting from a solver's resolved value.
    pub fn resolved<T: std::fmt::Display>(group: &str, name: &str, r: &Resolved<T>, unit: &str) -> Setting {
        Setting {
            group: group.into(),
            name: name.into(),
            value: Resolved { value: r.value.to_string(), source: r.source.clone(), locked: r.locked },
            unit: unit.into(),
            help: String::new(),
        }
    }

    /// A setting from a resolved number, shown with about four significant digits.
    pub fn resolved_num(group: &str, name: &str, r: &Resolved<f64>, unit: &str) -> Setting {
        Setting {
            group: group.into(),
            name: name.into(),
            value: Resolved { value: crate::html::num(r.value), source: r.source.clone(), locked: r.locked },
            unit: unit.into(),
            help: String::new(),
        }
    }

    pub fn help(mut self, h: &str) -> Setting {
        self.help = h.into();
        self
    }
}

/// Traffic light used for goals and findings.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Light {
    Green,
    Yellow,
    Red,
    /// Not enough data to say.
    Grey,
}

/// A named quantity the user cares about (a report, later a FloEFD-style goal), with its
/// history and verdict.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Goal {
    pub name: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub unit: String,
    /// How it is computed, in plain words ("force along +x on the part").
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub definition: String,
    pub stats: crate::goals::GoalStats,
    /// A transient event (a drop, an impact): the peak is the value to quote, and a
    /// convergence verdict on the mean does not apply.
    #[serde(default)]
    pub transient: bool,
    /// The value on one surface of the goal above it, which is split by surface: a row in the
    /// table, without a card.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub detail: bool,
    /// What the run found and where it stands at its end, as the program shows them; without it,
    /// the mean over the window, what the light says and the rule behind it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub standing: Option<Standing>,
}

/// A goal's value and where it stands at the end of the run, in the report's language.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Standing {
    /// The value to quote, with its unit: "103.4 Pa", "1.139 ± 0.052".
    pub value: String,
    /// In a word or two: "settled", "swings by 9 %".
    pub short: String,
    /// In a sentence: "Settled: it moved by 0.2 % over the last fifth of the run."
    pub sentence: String,
}

impl Goal {
    /// A goal of a steady (or statistically steady) run: the window mean is quoted.
    pub fn steady(name: &str, unit: &str, definition: &str, t: &[f64], y: &[f64]) -> Goal {
        Goal {
            name: name.into(),
            unit: unit.into(),
            definition: definition.into(),
            stats: crate::goals::GoalStats::of(t, y, Default::default()),
            transient: false,
            detail: false,
            standing: None,
        }
    }

    /// A goal of a transient event: the peak over the whole record is quoted.
    pub fn transient(name: &str, unit: &str, definition: &str, t: &[f64], y: &[f64]) -> Goal {
        let rule = crate::goals::ConvergenceRule { skip: 0.0, ..Default::default() };
        let mut stats = crate::goals::GoalStats::of(t, y, rule);
        stats.light = Light::Grey;
        stats.drift = None;
        Goal { name: name.into(), unit: unit.into(), definition: definition.into(), stats, transient: true, detail: false, standing: None }
    }
}

/// Severity of a preflight or run finding.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    Error,
    Warning,
    Info,
}

/// Something the reader should know: a preflight issue, a run warning.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Finding {
    pub severity: Severity,
    pub message: String,
    /// What to do about it, in plain words.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fix: Option<String>,
}

/// One curve of a plot.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Series {
    pub name: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// The unit of its values ("N"; empty for a number without one): its column heading in the
    /// plot's data, and a series in another unit than the first goes on the second axis.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub unit: String,
}

/// A line plot (a monitor of the case, or a study chart).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Plot {
    pub title: String,
    pub x_label: String,
    /// The first axis's title; from the series on it when empty.
    pub y_label: String,
    pub series: Vec<Series>,
    /// Its horizontal axis is the run, by step or by time: the first of it is a start-up, left out
    /// of the automatic vertical range ([`crate::plot::ranges`]). In any other plot (along a part,
    /// a histogram, a study) every point counts.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub history: bool,
    /// How it looks: title, axes and series ([`crate::plot`] draws it).
    #[serde(default, skip_serializing_if = "fluidcraft_case::plotstyle::PlotStyle::is_default")]
    pub style: fluidcraft_case::plotstyle::PlotStyle,
}

/// A picture (a scene) embedded in the report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Figure {
    pub caption: String,
    /// PNG file bytes.
    #[serde(skip)]
    pub png: Vec<u8>,
}

/// How the run went.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunInfo {
    /// "finished", "stopped", "failed", "running" or "not run".
    pub state: String,
    /// Why it ended (the stopping criterion that was met, or the error).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// It ended with a flow that cannot be: its values are no result.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub wrong: bool,
    pub steps: usize,
    /// It counted iterations towards a steady flow, not time steps: it has no simulated time, and
    /// what a value passes through on the way is no peak of the flow.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub steady: bool,
    pub simulated_time_s: f64,
    pub wall_time_s: f64,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub device: String,
    /// The stored run this report reads (`<output>/runs/<NNN>/`), when it came from disk.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stored: Option<String>,
}

/// The report's "Run" section: how the run went, in groups of rows (mesh, numerics, timing, how
/// it ended, how far the residuals fell). The words come already in the report's language.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunDetails {
    pub groups: Vec<RunGroup>,
}

/// One group of rows: of the Run section, or of what the case has been given ([`Report::described`]).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunGroup {
    pub title: String,
    pub rows: Vec<RunRow>,
}

/// One row: what, its value and, for a number the run takes, who chose it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunRow {
    pub name: String,
    pub value: String,
    /// `Some(true)`: yours; `Some(false)`: chosen automatically; `None`: not a setting.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yours: Option<bool>,
}

/// Advice set aside on purpose, with the reason given for it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Accepted {
    /// What the advice is about ("Cells across the part").
    pub advice: String,
    /// The object of the case it was given for.
    pub at: String,
    pub reason: String,
}

/// Who made the report, from what, and when (QA-01).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Stamp {
    pub software: String,
    pub version: String,
    /// UTC, ISO 8601.
    pub generated: String,
    /// SHA-256 of the case as saved and of each file its parts are read from.
    pub input_hash: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub case_file: Option<String>,
    /// The files its parts are read from, in the order of the parts.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub part_files: Vec<String>,
}

/// Everything a report shows.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Report {
    pub title: String,
    #[serde(default)]
    pub lang: Lang,
    pub fidelity: Fidelity,
    /// Banners under the title, such as "single case, calm water: not a basis for approval".
    #[serde(default)]
    pub notices: Vec<String>,
    pub stamp: Stamp,
    pub run: RunInfo,
    /// The "Run" section: mesh, numerics, timing, how the run ended; none without a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run_details: Option<RunDetails>,
    /// Key facts of the set-up in reading order: part, fluid, speed, Reynolds number.
    #[serde(default)]
    pub summary: Vec<(String, String)>,
    /// What is simulated, in groups of rows under the key facts: the physics, what each boundary does, what the solids are
    /// made of. The words come already in the report's language.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub described: Vec<RunGroup>,
    #[serde(default)]
    pub settings: Vec<Setting>,
    #[serde(default)]
    pub goals: Vec<Goal>,
    #[serde(default)]
    pub plots: Vec<Plot>,
    #[serde(default)]
    pub figures: Vec<Figure>,
    #[serde(default)]
    pub findings: Vec<Finding>,
    /// Advice set aside on purpose, each with its reason.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub accepted: Vec<Accepted>,
    /// Hull pressure panels.
    pub panels: Option<crate::sections::PanelSection>,
    /// Numerical health checks (VOF mass error, interface CFL).
    pub health: Vec<crate::sections::Health>,
    /// How well the grid resolves the flow's scales.
    pub resolution: Option<crate::resolution::Resolution>,
    /// Numerical uncertainty of the goals from a grid (and time-step) family.
    pub uncertainty: Vec<crate::uncertainty::Estimate>,
}

impl Report {
    /// The worst light over the goals; grey when there are none.
    pub fn overall(&self) -> Light {
        self.goals.iter().filter(|g| !g.transient).map(|g| g.stats.light).filter(|l| *l != Light::Grey).max().unwrap_or(Light::Grey)
    }
}
