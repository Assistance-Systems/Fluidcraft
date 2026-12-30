// SPDX-License-Identifier: AGPL-3.0-or-later
//! The best-practice advisor: checks a whole simulation, from the physics to the finished run,
//! against published CFD guidelines (ITTC, ERCOFTAC, COST 732, NASA TMR, …) and says, in
//! plain words, where it goes against them, why that matters, and what to do.
//!
//! It is rule-based and runs locally: no AI and no network. Each rule has a stable id
//! (`bp.<category>.<name>`), a category, a one-line title, the reason it exists and the
//! published source it follows ([`RULES`]). Rules read [`Facts`], a solver-neutral summary of
//! the case and its latest run that the command layer builds, and return ordinary
//! [`Issue`]s, so advice shows up wherever problems do: the tree's status colours, the
//! "Before you run" window, `case.check` and the MCP server, each with a one-click fix when
//! there is one.
//!
//! Going against best practice never blocks a run. A user who knows better accepts the
//! deviation with a reason ([`Accepted`]); it is kept in the case and listed in reports.
//! [`verdict`] places the case on the validity ladder ([`Stage`]): not runnable → against best
//! practice → ready to run → valid (converged, checked) → verified (grid study).

use fluidcraft_case::{Issue, NodePath, Severity};
use serde::{Deserialize, Serialize};

mod blade;
mod broadband;
mod combustion;
mod disk;
mod evaporation;
mod courant;
mod curvature;
mod dem;
mod elliptic_blending;
mod eulerian;
mod eulerian_size;
mod facts;
mod film;
mod film_icing;
mod lattice_les;
mod phase_change;
mod fire;
mod mesh_quality;
mod mixing;
mod mixture;
mod mooring;
mod plain;
mod mooring_dynamic;
mod porous;
mod pressure_solver;
mod two_d;
mod properties;
mod reynolds_stress;
mod rotation;
mod load_parts;
mod passage;
mod roughness;
mod rules;
mod solar;
mod solid;
mod spray;
mod transition;
mod unvalidated;
mod free_surface_scale;
mod gas;
mod turbulence_options;
mod viscous_stress;
mod vegetation;
mod ventilation;
mod vof;
mod wall_layers;
mod wind_site;

pub use blade::BladeFacts;
pub use broadband::BroadbandFacts;
pub use combustion::ReactionFacts;
pub use courant::{CourantPlanFacts, CourantRunFacts};
pub use curvature::CurvatureFacts;
pub use dem::{DemFacts, DemRunFacts};
pub use eulerian::EulerianFacts;
pub use evaporation::{EvaporationFacts, HeatedWall};
pub use facts::*;
pub use film::{FilmDroplets, FilmFacts, FilmWallRun, HeatedFilmWall};
pub use phase_change::{PhaseChangeFacts, PhaseChangeWall};
pub use fire::{FireFacts, OneFire, StillAir};
pub use mesh_quality::MeshQualityFacts;
pub use mixing::{parse_note as parse_mixing_note, MixingFacts, MixingPlaneFacts, MixingRunFacts};
pub use mixture::{MixtureFacts, SingleParticle};
pub use mooring::{MooringFacts, MooringLineFacts, MooringRunFacts};
pub use mooring_dynamic::DynamicLineFacts;
pub use porous::PorousFacts;
pub use two_d::{TwoDFacts, WAKE_3D_FROM_RE};
pub use pressure_solver::{ForcedSolver, PressureSolverFacts, AMG_SMALL_CELLS, DIC_SLOW_CELLS};
pub use properties::PropertyFacts;
pub use rotation::{RotationFacts, RotorFacts, RotorSurface};
pub use load_parts::LoadPartFacts;
pub use roughness::{FirstCells, GroundWall, HullWall, RoughWall, RoughnessFacts, WindOverGround};
pub use solar::SolarFacts;
pub use spray::{breakup_time_scale, DropletFacts, ErosionRunFacts, SprayFacts, IMPACTS_PER_FACE};
pub use free_surface_scale::FreeSurfaceScaleFacts;
pub use gas::GasFacts;
pub use unvalidated::{Validation, FAMILIES as UNVALIDATED_FAMILIES};
pub use turbulence_options::TurbulenceOptionFacts;
pub use viscous_stress::ViscousStressFacts;
pub use vegetation::{takes_the_terms, RoomFacts, VegetationFacts};
pub use ventilation::VentilationFacts;
pub use vof::{SurfaceTensionFacts, SurfaceZoneFacts, SurfaceZoneKind};
pub use wind_site::{WindFacts, WindStudyFacts};

/// What part of the simulation a rule looks at, in the order a user sets a case up.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Category {
    /// Flow regime, turbulence model, wall treatment, steady or transient.
    Physics,
    /// Size of the fluid domain around the body, blockage.
    Domain,
    /// Inlet turbulence and other boundary conditions.
    Boundaries,
    /// Cells across the body, wall resolution (y+), mesh quality.
    Mesh,
    /// Time step and run length.
    Time,
    /// Residuals, settled forces, stopping criteria.
    Convergence,
    /// Grid studies and numerical uncertainty.
    Verification,
}

impl Category {
    pub const ALL: [Category; 7] = [Category::Physics, Category::Domain, Category::Boundaries, Category::Mesh, Category::Time, Category::Convergence, Category::Verification];

    pub fn label(self) -> &'static str {
        match self {
            Category::Physics => "Physics",
            Category::Domain => "Domain",
            Category::Boundaries => "Boundary conditions",
            Category::Mesh => "Mesh",
            Category::Time => "Time step and run length",
            Category::Convergence => "Convergence",
            Category::Verification => "Verification",
        }
    }

    /// The category of an issue that no advisor rule raised, from the tree folder it sits in.
    pub fn of_node(node: &NodePath) -> Category {
        match node.segments().next().unwrap_or("") {
            "physics" | "materials" | "bodies" | "panels" | "frames" => Category::Physics,
            "regions" if node.segments().count() > 2 => Category::Boundaries,
            "regions" => Category::Domain,
            "meshes" | "geometry" => Category::Mesh,
            "stopping" | "reports" | "plots" => Category::Convergence,
            _ => Category::Physics,
        }
    }
}

/// One rule of the catalog: what it checks, why, and where the advice comes from.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RuleInfo {
    /// Stable id, also on every issue it raises (`issue.rule`).
    pub id: &'static str,
    pub category: Category,
    /// What the rule checks, as a short line.
    pub title: &'static str,
    /// Why it matters, in plain words.
    pub why: &'static str,
    /// The published guideline or paper it follows.
    pub source: &'static str,
}

pub use plain::{category_intro, main_problem, missing_plain, plain, plain_for};

/// Every rule of the advisor, in category order.
pub const RULES: &[RuleInfo] = rules::CATALOG;

/// The rule with this id.
pub fn rule(id: &str) -> Option<&'static RuleInfo> {
    RULES.iter().find(|r| r.id == id)
}

/// True for an issue the advisor raised (rule id `bp.…`).
pub fn is_advice(rule: &str) -> bool {
    rule.starts_with("bp.")
}

/// The category of any issue: the advisor rule's own, else from its tree node.
pub fn category_of(i: &Issue) -> Category {
    rule(&i.rule).map_or_else(|| Category::of_node(&i.node), |r| r.category)
}

/// Everything the advisor finds in these facts, setup and run rules together.
pub fn advise(f: &Facts) -> Vec<Issue> {
    rules::all(f)
}

/// A deviation from best practice the user made on purpose, with the reason. Kept in the case
/// file, so the next person (and the report) sees it.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Accepted {
    /// The advisor rule (`bp.…`).
    pub rule: String,
    /// The tree node the advice was at.
    pub node: NodePath,
    /// Why the deviation is fine for this case, in the user's words.
    pub reason: String,
}

impl Accepted {
    pub fn covers(&self, i: &Issue) -> bool {
        self.rule == i.rule && self.node == i.node
    }
}

/// Turn advice the user has accepted into tips (green in the tree) that say so, with the
/// reason. Only advisor rules can be accepted; errors stay errors.
pub fn apply_accepted(issues: Vec<Issue>, accepted: &[Accepted]) -> Vec<Issue> {
    issues
        .into_iter()
        .map(|mut i| {
            if !is_advice(&i.rule) || i.is_error() {
                return i;
            }
            if let Some(a) = accepted.iter().find(|a| a.covers(&i)) {
                i.severity = Severity::Info;
                i.message = format!("accepted deviation: {} (your reason: {})", i.message, a.reason);
                i.fix = None;
            }
            i
        })
        .collect()
}

/// True when the issue is advice the user has accepted (see [`apply_accepted`]).
pub fn is_accepted(i: &Issue) -> bool {
    is_advice(&i.rule) && i.message.starts_with("accepted deviation: ")
}

/// Whether the advice `rule` at tree node `node` can be accepted now: `found` is what the case
/// raises at this moment (its checks and the advisor's advice, before [`apply_accepted`]). An
/// acceptance of advice that is not firing there would be kept in the case and never matter, so
/// the rule must be one the advisor has, firing at exactly this node (names are case-sensitive),
/// and not an error. The `Err` says what is wrong and where the advice fires.
pub fn check_acceptable(rule_id: &str, node: &str, found: &[Issue]) -> Result<(), String> {
    let Some(known) = rule(rule_id) else {
        // an id of the case's own checks, or a misspelt rule
        return Err(match found.iter().find(|i| i.rule == rule_id) {
            Some(i) if i.is_error() => format!("\"{rule_id}\" is an error of the case, not best-practice advice: errors cannot be accepted, fix it"),
            Some(_) => format!("\"{rule_id}\" is a check of the case, not best-practice advice (advice.rules lists the advice that can be accepted)"),
            None => {
                let near = similar_rules(rule_id);
                let did_you_mean = if near.is_empty() { String::new() } else { format!(" (did you mean {}?)", near.join(" or ")) };
                format!("\"{rule_id}\" is not a rule of the advisor{did_you_mean}; advice.rules lists them")
            }
        });
    };
    let here: Vec<&Issue> = found.iter().filter(|i| i.rule == known.id).collect();
    if here.is_empty() {
        return Err(format!("\"{rule_id}\" is not firing in this case now, so there is nothing to accept: advice.list shows the advice there is"));
    }
    match here.iter().find(|i| i.node.0 == node) {
        Some(i) if i.is_error() => Err(format!("\"{rule_id}\" at \"{node}\" is an error here: errors cannot be accepted, fix it")),
        Some(_) => Ok(()),
        None => {
            let mut nodes: Vec<String> = vec![];
            for i in &here {
                let n = format!("\"{}\"", i.node.0);
                if !nodes.contains(&n) {
                    nodes.push(n);
                }
            }
            // a rule that fires at every boundary or report does not fill the answer
            const SHOWN: usize = 8;
            let more = nodes.len().saturating_sub(SHOWN);
            nodes.truncate(SHOWN);
            let more = if more > 0 { format!(", and {more} more") } else { String::new() };
            Err(format!("\"{rule_id}\" does not fire at \"{node}\" (tree node names are case-sensitive); it fires at: {}{more}", nodes.join(", ")))
        }
    }
}

/// The ids of the catalog closest to `id` (up to three), for a misspelt one.
pub fn similar_rules(id: &str) -> Vec<&'static str> {
    let id = id.to_lowercase();
    let tail = id.rsplit('.').next().unwrap_or("");
    let limit = (id.len() / 4).max(3);
    let mut scored: Vec<(usize, &'static str)> = RULES
        .iter()
        .map(|r| {
            let own = r.id.rsplit('.').next().unwrap_or("");
            (distance(&id, r.id).min(distance(tail, own) + 1), r.id)
        })
        .filter(|(d, _)| *d <= limit)
        .collect();
    scored.sort();
    scored.into_iter().take(3).map(|(_, r)| r).collect()
}

/// The edit distance between two strings (insertions, deletions and substitutions).
fn distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut diag = row[0];
        row[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let up = row[j + 1];
            row[j + 1] = (diag + usize::from(ca != *cb)).min(up + 1).min(row[j] + 1);
            diag = up;
        }
    }
    row[b.len()]
}

/// How far a case has come towards a simulation you can trust. Each stage needs the ones
/// before it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Stage {
    /// Something blocks the run.
    NotRunnable,
    /// It runs, but goes against best practice somewhere (and that is not accepted).
    AgainstBestPractice,
    /// The setup follows best practice; run it to see whether the result does too.
    ReadyToRun,
    /// The run finished, converged, and its checks (y+, settled forces) pass.
    Valid,
    /// Valid, and a grid study gives the numerical uncertainty of the results.
    Verified,
}

impl Stage {
    pub const ALL: [Stage; 5] = [Stage::NotRunnable, Stage::AgainstBestPractice, Stage::ReadyToRun, Stage::Valid, Stage::Verified];

    pub fn label(self) -> &'static str {
        match self {
            Stage::NotRunnable => "Cannot run",
            Stage::AgainstBestPractice => "Against best practice",
            Stage::ReadyToRun => "Ready to run",
            Stage::Valid => "Valid simulation",
            Stage::Verified => "Verified",
        }
    }

    /// What the stage means, in plain words.
    pub fn meaning(self) -> &'static str {
        match self {
            Stage::NotRunnable => "something must be fixed before the case can run",
            Stage::AgainstBestPractice => "the case runs, but the result may not be trustworthy where it goes against best practice",
            Stage::ReadyToRun => "the setup follows best practice; the run will show whether the result does too",
            Stage::Valid => "the run converged and its checks pass: the result is a valid simulation of this setup",
            Stage::Verified => "valid, and a grid study gives the numerical uncertainty of the results",
        }
    }
}

/// The worst open problem of one category.
#[derive(Clone, Debug, PartialEq, Serialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CategoryStatus {
    pub category: Category,
    /// None: nothing open (green).
    pub worst: Option<Severity>,
    /// Open errors and warnings.
    pub open: usize,
    /// Deviations accepted with a reason.
    pub accepted: usize,
}

/// Where a case stands on the validity ladder, and the next thing to do.
#[derive(Clone, Debug, PartialEq, Serialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Verdict {
    pub stage: Stage,
    /// The stage's name ("Rough answer" for a Draft that has run, which is no more than ready).
    pub label: String,
    /// What the stage means.
    pub meaning: String,
    /// The next step towards a valid simulation, in plain words.
    pub next: String,
    /// Open errors and warnings.
    pub open: usize,
    /// Deviations accepted with a reason.
    pub accepted: usize,
    pub categories: Vec<CategoryStatus>,
}

/// The verdict for a case with these issues (after [`apply_accepted`]), its latest run and
/// its grid study.
pub fn verdict(issues: &[Issue], run: Option<&RunFacts>, study: &StudyFacts) -> Verdict {
    let open: Vec<&Issue> = issues.iter().filter(|i| i.severity != Severity::Info).collect();
    let accepted = issues.iter().filter(|i| is_accepted(i)).count();
    let first = |sev: Severity| {
        let mut v: Vec<&&Issue> = open.iter().filter(|i| i.severity == sev).collect();
        v.sort_by_key(|i| category_of(i));
        v.first().map(|i| i.message.clone())
    };
    let ran = run.filter(|r| r.finished && r.failed.is_none());
    let (stage, next) = if let Some(m) = first(Severity::Error) {
        (Stage::NotRunnable, format!("fix: {m}"))
    } else if let Some(m) = first(Severity::Warning) {
        (Stage::AgainstBestPractice, format!("{m}; fix it, or accept the deviation with a reason"))
    } else if ran.is_none() {
        let why = match run {
            Some(r) if r.failed.is_some() => "the last run failed; run again once the setup is fixed",
            // (stopped before its first step it left nothing to go on with: the case is as before)
            Some(r) if r.stopped_early && r.steps > 0 => "the run was stopped before its result had settled: Run goes on from there, and the run checks follow when it ends",
            Some(r) if !r.finished && !r.stopped_early => "the run is going; the run checks follow when it ends",
            // the run is not the case's: its checks were not made
            _ if issues.iter().any(|i| i.rule == "bp.convergence.run_outdated") => "the case changed since the run: run it again to check the result",
            _ => "run the case; residuals, settled forces and wall y+ are checked when it ends",
        };
        (Stage::ReadyToRun, why.to_string())
    } else if ran.is_some_and(|r| r.draft) {
        (Stage::ReadyToRun, "run at Standard for a result to use".to_string())
    } else if !study.uncertainty {
        (Stage::Valid, "for numbers to hand over, run a grid study (three grids, each about 1.4× finer) to get their numerical uncertainty".to_string())
    } else {
        (Stage::Verified, "done: report the results with their uncertainty and the accepted deviations".to_string())
    };
    let categories = Category::ALL
        .iter()
        .map(|&c| {
            let mine: Vec<&Issue> = issues.iter().filter(|i| category_of(i) == c).collect();
            CategoryStatus {
                category: c,
                worst: mine.iter().filter(|i| i.severity != Severity::Info).map(|i| i.severity).max(),
                open: mine.iter().filter(|i| i.severity != Severity::Info).count(),
                accepted: mine.iter().filter(|i| is_accepted(i)).count(),
            }
        })
        .collect();
    // (a Draft that has run is no more than ready, but the words say that it ran)
    let (label, meaning) = match stage {
        Stage::ReadyToRun if ran.is_some_and(|r| r.draft) => ("Rough answer", "the setup follows best practice, and its Draft run gave a rough answer on a coarse mesh"),
        s => (s.label(), s.meaning()),
    };
    Verdict { stage, label: label.into(), meaning: meaning.into(), next, open: open.len(), accepted, categories }
}

#[cfg(test)]
mod tests;
