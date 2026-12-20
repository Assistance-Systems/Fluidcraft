// SPDX-License-Identifier: AGPL-3.0-or-later
//! Validation case definitions: `validation/<id>/{case.toml, reference.csv, tolerances.toml, README.md}`.

use serde::Deserialize;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

/// How long a run may take, cheapest first. A run is selected when its tier is at or below the
/// requested one.
#[derive(Deserialize, Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "lowercase")]
pub enum Tier {
    /// a few minutes for the whole suite on a laptop; part of `cargo xtask check`
    Quick,
    /// up to about half an hour per case
    Standard,
    /// the published numbers: finest grids, hours on a small machine
    Full,
}

impl Tier {
    pub fn parse(s: &str) -> Result<Tier, String> {
        match s {
            "quick" => Ok(Tier::Quick),
            "standard" => Ok(Tier::Standard),
            "full" => Ok(Tier::Full),
            _ => Err(format!("unknown tier '{s}' (quick, standard, full)")),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Tier::Quick => "quick",
            Tier::Standard => "standard",
            Tier::Full => "full",
        }
    }
}

#[derive(Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Status {
    /// meets the published reference within its tolerances
    Validated,
    /// some metrics meet the reference, others are known to miss (see README)
    Partial,
    /// runs, but does not yet meet the reference; checks are reported, never fail the suite
    NotValidated,
    /// verification against an exact or manufactured solution (no experiment)
    Verified,
}

impl Status {
    pub fn label(self) -> &'static str {
        match self {
            Status::Validated => "validated",
            Status::Partial => "partial",
            Status::NotValidated => "not validated",
            Status::Verified => "verified",
        }
    }
}

#[derive(Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum RunnerKind {
    /// `target/release/fluidcraft <args>` in a scratch directory; metrics are read from the
    /// `results/validation.jsonl` lines the run writes
    Fluidcraft,
    /// `cargo test --release -p <package> --test <test> <filter>`; the test asserts its own
    /// tolerances, the verdict is the exit status
    CargoTest,
}

#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Run {
    /// name of the grid or variant ("coarse", "n20", "stl", ...), used by checks
    pub grid: String,
    pub tier: Tier,
    /// arguments to the fluidcraft binary (runner = "fluidcraft")
    #[serde(default)]
    pub args: Vec<String>,
    /// runner = "cargo-test"
    pub package: Option<String>,
    pub test: Option<String>,
    pub filter: Option<String>,
    /// needs a GPU (`--gpu` on the xtask command line); skipped otherwise
    #[serde(default)]
    pub gpu: bool,
    /// the test is `#[ignore]` (too slow for `cargo test`): run it with `--ignored`
    #[serde(default)]
    pub ignored: bool,
}

/// The `[harness]` table of a case.toml: how `cargo xtask validate` runs the case. The rest
/// of case.toml is free-form and belongs to the case (physical set-up, parameters) and to
/// the test or solver that reads it.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Harness {
    /// lbm, fv, mesh, motion, vof, overset, ...
    pub solver: String,
    pub status: Status,
    /// roadmap work package(s), e.g. "VAL-02"
    #[serde(default)]
    pub work_package: String,
    /// what the case exercises, one line
    pub tests: String,
    /// where the full write-up lives, relative to the repository root (e.g. a VALIDATION.md
    /// anchor); the case README if empty
    #[serde(default)]
    pub doc: String,
    pub runner: RunnerKind,
    /// the physical problem this case checks, shared by cases of different solvers or models
    /// (e.g. "cylinder-2d1"); default: the id without the solver prefix, see validation/phenomena.toml
    pub phenomenon: Option<String>,
    /// the solver family and model it checks (e.g. "lattice Boltzmann", "finite volume, SST")
    pub model: Option<String>,
    /// ordered coarse → fine
    #[serde(rename = "run")]
    pub runs: Vec<Run>,
    /// runs that form a refinement study
    #[serde(default)]
    pub grid_family: Vec<String>,
}

/// One `[[user]]` entry of a case.toml: a run a user starts from the Windows package
/// (`validation/<id>/<label>.bat`), documented on the case's page in `documentation/`.
/// Only cases the shipped `fluidcraft` binary can run have one; the rest are run from source.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct UserRun {
    /// file name of the .bat without extension, ASCII ("Start (GPU)")
    pub label: String,
    /// arguments to fluidcraft.exe
    pub args: Vec<String>,
    /// rough run time on a desktop with a mid-range GPU
    pub minutes: Option<f64>,
    /// what the user should see, one line ("C_D inside 1.059-1.124")
    #[serde(default)]
    pub expect: String,
}

#[derive(Deserialize)]
struct CaseFile {
    title: Option<String>,
    name: Option<String>,
    harness: Option<Harness>,
    #[serde(default)]
    user: Vec<UserRun>,
}

#[derive(Clone, Debug)]
pub struct Case {
    /// the folder name
    pub id: String,
    pub title: String,
    pub solver: String,
    pub status: Status,
    pub work_package: String,
    pub tests: String,
    pub doc: String,
    pub runner: RunnerKind,
    pub phenomenon: Option<String>,
    pub model: Option<String>,
    pub runs: Vec<Run>,
    pub dir: PathBuf,
    /// runs offered to users in the Windows package (`[[user]]`)
    pub user: Vec<UserRun>,
    /// set when the case cannot be run (no [harness] table, ...); the case then fails
    pub problem: Option<String>,
}

/// One tolerance check (`[[check]]` in tolerances.toml).
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Check {
    pub metric: String,
    /// only results from this run (grid name); all runs if absent
    pub grid: Option<String>,
    /// only results with this `case` field in validation.jsonl
    pub case: Option<String>,
    /// only results whose params match all of these
    #[serde(default)]
    pub when: BTreeMap<String, toml::Value>,
    /// |error against the reference| in percent
    pub max_abs_error_pct: Option<f64>,
    /// |value|
    pub max_abs: Option<f64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    /// value inside the reference band published with the benchmark
    #[serde(default)]
    pub in_reference_band: bool,
    /// reported but never fails the suite (known gap, see README)
    #[serde(default)]
    pub informational: bool,
    /// why this tolerance; shown when it fails
    #[serde(default)]
    pub note: String,
}

/// Two runs must give the same metric (`[[parity]]`): CPU against GPU, whole-domain motion
/// against overset, analytic geometry against STL.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Parity {
    pub metric: String,
    /// exactly two run names
    pub grids: [String; 2],
    /// |a − b| / |a|
    pub max_rel_diff: f64,
    #[serde(default)]
    pub informational: bool,
    #[serde(default)]
    pub note: String,
}

/// Observed order of convergence over a grid family (`[[order]]`).
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Order {
    pub metric: String,
    /// run names, coarse to fine; consecutive pairs are compared
    pub grids: Vec<String>,
    /// grid refinement ratio between consecutive runs (h_coarse / h_fine)
    pub ratio: f64,
    /// lowest acceptable observed order on the finest pair
    pub min_order: f64,
    /// "error_pct" (error against the reference) or "value" (metric is itself an error)
    #[serde(default = "default_order_of")]
    pub of: String,
    /// only results whose params match all of these
    #[serde(default)]
    pub when: BTreeMap<String, toml::Value>,
    #[serde(default)]
    pub informational: bool,
    #[serde(default)]
    pub note: String,
}

fn default_order_of() -> String {
    "error_pct".into()
}

/// The harness reads only the `[[check]]`, `[[parity]]` and `[[order]]` arrays; other tables
/// in tolerances.toml belong to the test that reads them (runner = "cargo-test").
#[derive(Deserialize, Debug, Default)]
pub struct Tolerances {
    #[serde(default, rename = "check")]
    pub checks: Vec<Check>,
    #[serde(default)]
    pub parity: Vec<Parity>,
    #[serde(default)]
    pub order: Vec<Order>,
}

/// One row of reference.csv: `case,metric,value,lo,hi,source`.
#[derive(Clone, Debug)]
pub struct Reference {
    pub case: String,
    pub metric: String,
    pub value: f64,
    pub lo: Option<f64>,
    pub hi: Option<f64>,
    pub source: String,
}

pub fn validation_dir() -> PathBuf {
    crate::root().join("validation")
}

pub fn load_all() -> Result<Vec<Case>, String> {
    let mut cases = Vec::new();
    let dir = validation_dir();
    let mut entries: Vec<_> = fs::read_dir(&dir).map_err(|e| format!("{}: {e}", dir.display()))?.flatten().collect();
    entries.sort_by_key(|e| e.file_name());
    for e in entries {
        let p = e.path();
        let name = e.file_name().to_string_lossy().to_string();
        if !p.is_dir() || name.starts_with('_') || name.starts_with('.') {
            continue;
        }
        cases.push(load(&p)?);
    }
    Ok(cases)
}

pub fn load(dir: &Path) -> Result<Case, String> {
    let f = dir.join("case.toml");
    let s = fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
    let file: CaseFile = toml::from_str(&s).map_err(|e| format!("{}: {e}", f.display()))?;
    let id = dir.file_name().unwrap().to_string_lossy().to_string();
    let title = file.title.or(file.name).unwrap_or_else(|| id.clone());
    let Some(h) = file.harness else {
        return Ok(Case {
            id,
            title,
            solver: "?".into(),
            status: Status::NotValidated,
            work_package: String::new(),
            tests: String::new(),
            doc: String::new(),
            runner: RunnerKind::CargoTest,
            phenomenon: None,
            model: None,
            runs: vec![],
            dir: dir.to_path_buf(),
            user: file.user,
            problem: Some(format!("{}: no [harness] table, so the suite cannot run this case (see validation/_template/case.toml)", f.display())),
        });
    };
    let mut problem = None;
    for r in &h.runs {
        match h.runner {
            RunnerKind::Fluidcraft if r.args.is_empty() => problem = Some(format!("{}: run '{}' has no args", f.display(), r.grid)),
            RunnerKind::CargoTest if r.package.is_none() || r.test.is_none() => problem = Some(format!("{}: run '{}' needs package and test", f.display(), r.grid)),
            _ => {}
        }
    }
    for g in &h.grid_family {
        if !h.runs.iter().any(|r| &r.grid == g) {
            problem = Some(format!("{}: grid_family names '{g}', which is not a run", f.display()));
        }
    }
    for u in &file.user {
        if u.args.is_empty() || u.label.is_empty() || !u.label.chars().all(|c| c.is_ascii_alphanumeric() || " ,.()+-_".contains(c)) {
            problem = Some(format!("{}: [[user]] '{}' needs args and an ASCII label (letters, digits, space , . ( ) + - _)", f.display(), u.label));
        }
    }
    if h.runs.is_empty() {
        problem = Some(format!("{}: [harness] has no [[harness.run]]", f.display()));
    }
    for need in ["README.md", "tolerances.toml", "reference.csv"] {
        if !dir.join(need).exists() {
            problem = Some(format!("{}: missing {need} (every case has case.toml, reference.csv, tolerances.toml, README.md)", dir.display()));
        }
    }
    Ok(Case {
        id,
        title,
        solver: h.solver,
        status: h.status,
        work_package: h.work_package,
        tests: h.tests,
        doc: h.doc,
        runner: h.runner,
        phenomenon: h.phenomenon,
        model: h.model,
        runs: h.runs,
        dir: dir.to_path_buf(),
        user: file.user,
        problem,
    })
}

impl Case {
    pub fn tolerances(&self) -> Result<Tolerances, String> {
        let f = self.dir.join("tolerances.toml");
        let s = fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
        let t: Tolerances = toml::from_str(&s).map_err(|e| format!("{}: {e}", f.display()))?;
        for c in &t.checks {
            let n = [c.max_abs_error_pct.is_some(), c.max_abs.is_some(), c.min.is_some() || c.max.is_some(), c.in_reference_band].iter().filter(|b| **b).count();
            if n == 0 {
                return Err(format!("{}: check on '{}' has no criterion", f.display(), c.metric));
            }
            if let Some(g) = &c.grid {
                if !self.runs.iter().any(|r| &r.grid == g) {
                    return Err(format!("{}: check on '{}' names grid '{g}', which is not a run", f.display(), c.metric));
                }
            }
        }
        let runs = |gs: &[String], what: &str| -> Result<(), String> {
            for g in gs {
                if !self.runs.iter().any(|r| &r.grid == g) {
                    return Err(format!("{}: {what} names grid '{g}', which is not a run", f.display()));
                }
            }
            Ok(())
        };
        for p in &t.parity {
            runs(&p.grids, "parity")?;
        }
        for o in &t.order {
            runs(&o.grids, "order")?;
            if o.grids.len() < 2 || o.ratio <= 1.0 {
                return Err(format!("{}: order on '{}' needs two or more grids and ratio > 1", f.display(), o.metric));
            }
            if o.of != "error_pct" && o.of != "value" {
                return Err(format!("{}: order.of is 'error_pct' or 'value'", f.display()));
            }
        }
        Ok(t)
    }

    pub fn references(&self) -> Result<Vec<Reference>, String> {
        let f = self.dir.join("reference.csv");
        let s = fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
        let mut out = Vec::new();
        for (i, line) in s.lines().enumerate() {
            let line = line.trim();
            if i == 0 || line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = splitn_csv(line);
            if cols.len() < 6 {
                return Err(format!("{}:{}: expected case,metric,value,lo,hi,source", f.display(), i + 1));
            }
            let num = |s: &str| -> Result<Option<f64>, String> {
                if s.trim().is_empty() {
                    Ok(None)
                } else {
                    s.trim().parse().map(Some).map_err(|_| format!("{}:{}: '{s}' is not a number", f.display(), i + 1))
                }
            };
            out.push(Reference {
                case: cols[0].trim().into(),
                metric: cols[1].trim().into(),
                value: num(cols[2])?.ok_or_else(|| format!("{}:{}: value is empty", f.display(), i + 1))?,
                lo: num(cols[3])?,
                hi: num(cols[4])?,
                source: cols[5].trim().trim_matches('"').into(),
            });
        }
        Ok(out)
    }

    pub fn min_tier(&self) -> Tier {
        self.runs.iter().map(|r| r.tier).min().unwrap_or(Tier::Full)
    }
}

/// Split on commas, keeping a final quoted field (the source) whole.
fn splitn_csv(line: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut rest = line;
    for _ in 0..5 {
        match rest.find(',') {
            Some(i) => {
                out.push(&rest[..i]);
                rest = &rest[i + 1..];
            }
            None => break,
        }
    }
    out.push(rest);
    out
}

/// `cargo xtask new-case <id>`
pub fn new_case(args: &[String]) -> Result<bool, String> {
    let pos = crate::positional(args, &["--solver", "--title"]);
    let Some(id) = pos.first() else {
        return Err("usage: cargo xtask new-case <id> [--solver fv] [--title \"...\"]".into());
    };
    if !id.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-') {
        return Err("case ids use lower-case letters, digits and '-', e.g. fv-backward-step".into());
    }
    let solver = crate::opt(args, "--solver").unwrap_or("fv");
    let title = crate::opt(args, "--title").unwrap_or("TODO: title");
    let template = validation_dir().join("_template");
    let dest = validation_dir().join(id);
    if dest.exists() {
        return Err(format!("{} already exists", dest.display()));
    }
    fs::create_dir_all(&dest).map_err(|e| e.to_string())?;
    for f in ["case.toml", "reference.csv", "tolerances.toml", "README.md"] {
        let s = fs::read_to_string(template.join(f)).map_err(|e| format!("template {f}: {e}"))?;
        let s = s.replace("{{id}}", id).replace("{{solver}}", solver).replace("{{title}}", title);
        fs::write(dest.join(f), s).map_err(|e| e.to_string())?;
    }
    println!("created {}", dest.display());
    println!("next: fill in case.toml (runs), reference.csv (with sources), tolerances.toml, README.md;");
    println!("      then `cargo xtask validate {id}` and `cargo xtask catalog`.");
    Ok(true)
}

const BEGIN: &str = "<!-- BEGIN CATALOG (generated by `cargo xtask catalog`; do not edit by hand) -->";
const END: &str = "<!-- END CATALOG -->";

/// `cargo xtask catalog`: the case table in validation/README.md.
pub fn catalog() -> Result<bool, String> {
    let cases = load_all()?;
    let mut t = String::from("| Case | Solver | What it tests | Status | Runs (tier) | Work package |\n|---|---|---|---|---|---|\n");
    for c in &cases {
        let runs: Vec<String> = c.runs.iter().map(|r| format!("{} ({}{})", r.grid, r.tier.name(), if r.gpu { ", GPU" } else { "" })).collect();
        // doc is relative to the repository root; the table lives in validation/
        let link = if c.doc.is_empty() { format!("{}/README.md", c.id) } else { format!("../{}", c.doc) };
        t.push_str(&format!("| [{}]({}) {} | {} | {} | {} | {} | {} |\n", c.id, link, c.title, c.solver, c.tests, c.status.label(), runs.join(", "), c.work_package));
    }
    let f = validation_dir().join("README.md");
    let s = fs::read_to_string(&f).map_err(|e| e.to_string())?;
    let (Some(a), Some(b)) = (s.find(BEGIN), s.find(END)) else {
        return Err(format!("{}: catalog markers not found", f.display()));
    };
    let new = format!("{}{BEGIN}\n{t}{}", &s[..a], &s[b..]);
    fs::write(&f, new).map_err(|e| e.to_string())?;
    println!("wrote the table of {} cases to {}", cases.len(), f.display());
    Ok(true)
}
