// SPDX-License-Identifier: AGPL-3.0-or-later
//! The validation ledger: every validation run ever recorded, and which cases need a new run.
//!
//! * `results/validation_runs.jsonl` is the database: append-only, one JSON object per case
//!   run (case, tier, verdict, checks, commit, date, machine, and `inputs`).
//! * `inputs` is a fingerprint of everything the case's result depends on: the source files of
//!   the crates its runs use (and the crates they depend on), plus `validation/<id>/`. It is
//!   computed from the files as they are on disk, so it does not depend on the commit.
//!   When the fingerprint of today's files differs from the one recorded, the case is **stale**:
//!   the code changed since it last ran and it should run again.
//! * `validation/STATUS.md` is the generated view of the ledger (`cargo xtask status`).
//!
//! `cargo xtask validate --record` and `cargo xtask check` append to the ledger by themselves,
//! and a run that repeats an earlier one on identical files is not written twice.

use crate::case::{self, Case, Tier};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

pub fn ledger_path(root: &Path) -> PathBuf {
    root.join("results").join("validation_runs.jsonl")
}

fn fnv(h: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *h ^= *b as u64;
        *h = h.wrapping_mul(0x100000001b3);
    }
}

fn run_out(root: &Path, prog: &str, args: &[&str]) -> String {
    Command::new(prog).current_dir(root).args(args).output().ok().map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string()).unwrap_or_default()
}

/// Workspace packages: name -> (directory relative to the workspace root, path dependencies).
fn workspace(root: &Path) -> BTreeMap<String, (String, Vec<String>)> {
    let out = run_out(root, env!("CARGO"), &["metadata", "--no-deps", "--format-version", "1", "--offline"]);
    let v: Value = serde_json::from_str(&out).unwrap_or(Value::Null);
    let mut m = BTreeMap::new();
    for p in v["packages"].as_array().into_iter().flatten() {
        let name = p["name"].as_str().unwrap_or("").to_string();
        let manifest = PathBuf::from(p["manifest_path"].as_str().unwrap_or(""));
        let dir = manifest.parent().and_then(|d| d.strip_prefix(root).ok()).map(|d| d.to_string_lossy().replace('\\', "/")).unwrap_or_default();
        let deps = p["dependencies"].as_array().into_iter().flatten().filter(|d| d["path"].is_string()).filter_map(|d| d["name"].as_str().map(String::from)).collect();
        m.insert(name, (dir, deps));
    }
    m
}

/// The packages a case's result depends on: those its runs use, with their path dependencies.
fn packages_of(c: &Case, ws: &BTreeMap<String, (String, Vec<String>)>) -> BTreeSet<String> {
    let mut seed: BTreeSet<String> = c.runs.iter().map(|r| r.package.clone().unwrap_or_else(|| "fluidcraft".into())).collect();
    // a case run through the binary may still exercise the solver it is filed under
    for (solver, pkg) in [("fv", "fluidcraft-fv"), ("vof", "fluidcraft-fv"), ("waves", "fluidcraft-waves"), ("overset", "fluidcraft-overset"), ("motion", "fluidcraft-motion")] {
        if c.solver == solver {
            seed.insert(pkg.into());
        }
    }
    let mut all = BTreeSet::new();
    let mut todo: Vec<String> = seed.into_iter().collect();
    while let Some(p) = todo.pop() {
        if !ws.contains_key(&p) || !all.insert(p.clone()) {
            continue;
        }
        todo.extend(ws[&p].1.iter().cloned());
    }
    all
}

/// Fingerprint of the files a case's result depends on, as they are on disk now.
pub struct Fingerprints {
    root: PathBuf,
    ws: BTreeMap<String, (String, Vec<String>)>,
    cache: BTreeMap<Vec<String>, String>,
}

impl Fingerprints {
    pub fn new(root: &Path) -> Self {
        Fingerprints { root: root.to_path_buf(), ws: workspace(root), cache: BTreeMap::new() }
    }

    pub fn of(&mut self, c: &Case) -> String {
        let mut dirs: BTreeSet<String> = BTreeSet::new();
        for p in packages_of(c, &self.ws) {
            let d = &self.ws[&p].0;
            if d.is_empty() {
                // the root package: its sources, not the whole repository
                dirs.insert("src".into());
                dirs.insert("Cargo.toml".into());
            } else {
                dirs.insert(d.clone());
            }
        }
        dirs.insert("Cargo.lock".into());
        dirs.insert(format!("validation/{}", c.id));
        let key: Vec<String> = dirs.into_iter().collect();
        if let Some(h) = self.cache.get(&key) {
            return h.clone();
        }
        let mut args = vec!["ls-files", "-co", "--exclude-standard", "-z", "--"];
        args.extend(key.iter().map(String::as_str));
        let list = run_out(&self.root, "git", &args);
        let mut names: Vec<&str> = list.split('\0').filter(|s| !s.is_empty()).collect();
        names.sort();
        let mut h: u64 = 0xcbf29ce484222325;
        for n in names {
            if let Ok(bytes) = fs::read(self.root.join(n)) {
                fnv(&mut h, n.as_bytes());
                fnv(&mut h, &bytes);
            }
        }
        let s = format!("{h:016x}");
        self.cache.insert(key, s.clone());
        s
    }
}

/// Phenomenon and model of a case: its own [harness] keys, then validation/phenomena.toml,
/// then the defaults (id without the solver prefix, the solver's name).
pub fn classify(root: &Path, c: &Case) -> (String, String) {
    let table: toml::Table = fs::read_to_string(root.join("validation").join("phenomena.toml")).ok().and_then(|t| t.parse().ok()).unwrap_or_default();
    let solver_name = table.get("solver_names").and_then(|t| t.get(&c.solver)).and_then(|v| v.as_str()).unwrap_or(&c.solver).to_string();
    let mut phen = c.id.strip_prefix(&format!("{}-", c.solver)).unwrap_or(&c.id).to_string();
    let mut model = solver_name;
    for r in table.get("rule").and_then(|r| r.as_array()).into_iter().flatten() {
        let prefix = r.get("prefix").and_then(|v| v.as_str()).unwrap_or("\u{0}");
        if let Some(rest) = c.id.strip_prefix(prefix) {
            if let Some(p) = r.get("phenomenon").and_then(|v| v.as_str()) {
                phen = p.to_string();
            }
            if let Some(m) = r.get("model").and_then(|v| v.as_str()) {
                model = m.replace("{rest}", rest);
            }
            break;
        }
    }
    (c.phenomenon.clone().unwrap_or(phen), c.model.clone().unwrap_or(model))
}

/// The version a run is made on: the workspace version and `git describe`.
fn version(root: &Path) -> (String, String) {
    let toml: toml::Table = fs::read_to_string(root.join("Cargo.toml")).ok().and_then(|t| t.parse().ok()).unwrap_or_default();
    let v = toml.get("workspace").and_then(|w| w.get("package")).and_then(|p| p.get("version")).and_then(|v| v.as_str()).unwrap_or("").to_string();
    (v, run_out(root, "git", &["describe", "--tags", "--always"]))
}

pub fn read(root: &Path) -> Vec<Value> {
    fs::read_to_string(ledger_path(root)).unwrap_or_default().lines().filter_map(|l| serde_json::from_str(l).ok()).collect()
}

fn same_run(r: &Value, case: &str, tier: &str, gpu: bool) -> bool {
    r["case"] == case && r["tier"] == tier && r["gpu"].as_bool().unwrap_or(false) == gpu
}

/// Append run results to the ledger (a repeat of the last run on identical files is skipped).
/// `summary` items hold case, verdict, seconds, checks (see validate::outcome_json).
pub fn record(root: &Path, summary: &[Value], tier: Tier, gpu: bool, note: Option<&str>) -> Result<usize, String> {
    let cases = case::load_all()?;
    let mut fp = Fingerprints::new(root);
    let old = read(root);
    let commit = run_out(root, "git", &["rev-parse", "--short", "HEAD"]);
    let dirty = !run_out(root, "git", &["status", "--porcelain", "--untracked-files=no"]).is_empty();
    let host = run_out(root, "hostname", &[]);
    let ver = version(root);
    let ts = run_out(root, "date", &["-u", "+%Y-%m-%dT%H:%M:%SZ"]);
    let f = ledger_path(root);
    fs::create_dir_all(f.parent().unwrap()).map_err(|e| e.to_string())?;
    let mut w = OpenOptions::new().create(true).append(true).open(&f).map_err(|e| e.to_string())?;
    let mut n = 0;
    for s in summary {
        let id = s["case"].as_str().unwrap_or("");
        let verdict = s["verdict"].as_str().unwrap_or("");
        if verdict == "skipped" {
            continue;
        }
        let Some(c) = cases.iter().find(|c| c.id == id) else { continue };
        let inputs = fp.of(c);
        let last = old.iter().rev().find(|r| same_run(r, id, tier.name(), gpu));
        if note.is_none() && last.is_some_and(|l| l["inputs"] == inputs && l["verdict"] == verdict) {
            continue;
        }
        let mut r = s.clone();
        r["tier"] = json!(tier.name());
        r["gpu"] = json!(gpu);
        r["commit"] = json!(commit);
        r["dirty"] = json!(dirty);
        r["host"] = json!(host);
        r["ts"] = json!(ts);
        r["inputs"] = json!(inputs);
        let (phen, model) = classify(root, c);
        r["phenomenon"] = json!(phen);
        r["model"] = json!(model);
        r["version"] = json!(ver.0);
        r["describe"] = json!(ver.1);
        // the configurations (grid/variant runs) this record covers
        r["configurations"] =
            json!(c.runs.iter().filter(|x| x.tier <= tier && (gpu || !x.gpu)).map(|x| format!("{}{}", x.grid, if x.gpu { " (GPU)" } else { "" })).collect::<Vec<_>>());
        if let Some(n) = note {
            r["note"] = json!(n);
        }
        // in one write, so that two runs that end at once do not mix their rows
        w.write_all(format!("{r}\n").as_bytes()).map_err(|e| e.to_string())?;
        n += 1;
    }
    Ok(n)
}

struct Row<'a> {
    case: &'a Case,
    last: Option<&'a Value>,
    fresh: bool,
}

fn rows<'a>(cases: &'a [Case], ledger: &'a [Value], fp: &mut Fingerprints) -> Vec<Row<'a>> {
    cases
        .iter()
        .map(|c| {
            let last = ledger.iter().rev().find(|r| r["case"] == c.id.as_str());
            let fresh = last.is_some_and(|l| l["inputs"] == fp.of(c).as_str());
            Row { case: c, last, fresh }
        })
        .collect()
}

fn state(r: &Row) -> &'static str {
    match (r.last, r.fresh) {
        (None, _) => "never run",
        (Some(_), true) => "up to date",
        (Some(_), false) => "STALE",
    }
}

/// `cargo xtask status [--run] [--tier T] [--gpu] [--no-write]`
pub fn status(args: &[String]) -> Result<bool, String> {
    let root = crate::root();
    let cases = case::load_all()?;
    let ledger = read(&root);
    let mut fp = Fingerprints::new(&root);
    let rs = rows(&cases, &ledger, &mut fp);
    let count = |s: &str| rs.iter().filter(|r| state(r) == s).count();
    let failing = rs.iter().filter(|r| r.last.is_some_and(|l| l["verdict"] == "FAIL")).count();
    println!("{} cases: {} up to date, {} stale, {} never run, {} failing at their last run", rs.len(), count("up to date"), count("STALE"), count("never run"), failing);
    if !crate::flag(args, "--no-write") {
        write_status(&root, &rs)?;
        println!("wrote validation/STATUS.md");
    }
    if crate::flag(args, "--run") {
        let tier = Tier::parse(crate::opt(args, "--tier").unwrap_or("quick"))?;
        let todo: Vec<&Case> = rs.iter().filter(|r| state(r) != "up to date" && r.case.runs.iter().any(|x| x.tier == tier)).map(|r| r.case).collect();
        println!("running {} stale or never-run cases at tier {} ...", todo.len(), tier.name());
        let out = crate::validate::run_cases(&todo, tier, false, crate::flag(args, "--gpu"), true)?;
        let ledger = read(&root);
        let mut fp = Fingerprints::new(&root);
        write_status(&root, &rows(&cases, &ledger, &mut fp))?;
        return Ok(out.iter().all(|o| o.verdict != crate::validate::Verdict::Fail));
    }
    for r in rs.iter().filter(|r| state(r) != "up to date") {
        println!("  {:<10} {}", state(r), r.case.id);
    }
    Ok(true)
}

fn write_status(root: &Path, rs: &[Row]) -> Result<(), String> {
    let count = |s: &str| rs.iter().filter(|r| state(r) == s).count();
    let mut o = String::new();
    o.push_str("<!-- generated by `cargo xtask status` from results/validation_runs.jsonl; do not edit by hand -->\n");
    o.push_str("# Validation status\n\n");
    o.push_str("Which cases have been run, with what result, and which need a new run because the code they\n");
    o.push_str("depend on has changed since. The full history is `results/validation_runs.jsonl`.\n\n");
    o.push_str(&format!("**{} cases: {} up to date, {} stale, {} never run.**\n\n", rs.len(), count("up to date"), count("STALE"), count("never run")));
    o.push_str("*Up to date*: the source of the crates the case uses and its own folder are byte for byte what they were at the last recorded run. *Stale*: something changed since, so run it again (`cargo xtask status --run`). The \"Declared\" column is the status the case claims in its case.toml; \"Last run\" is the ledger.\n\n");
    o.push_str(
        "| Case | Phenomenon | Model | Declared | State | Last result | Tier | Version | Last run (UTC) | Commit | Machine |\n|---|---|---|---|---|---|---|---|---|---|---|\n",
    );
    for r in rs {
        let (phen, model) = classify(root, r.case);
        let (v, t, ts, c, h, ver) = match r.last {
            Some(l) => (
                l["verdict"].as_str().unwrap_or("").to_string(),
                format!("{}{}", l["tier"].as_str().unwrap_or(""), if l["gpu"].as_bool().unwrap_or(false) { " + GPU" } else { "" }),
                l["ts"].as_str().unwrap_or("").replace('T', " ").trim_end_matches('Z').to_string(),
                format!("{}{}", l["commit"].as_str().unwrap_or(""), if l["dirty"].as_bool().unwrap_or(false) { "+" } else { "" }),
                l["host"].as_str().unwrap_or("").to_string(),
                l["version"].as_str().unwrap_or("").to_string(),
            ),
            None => Default::default(),
        };
        o.push_str(&format!("| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |\n", r.case.id, phen, model, r.case.status.label(), state(r), v, t, ver, ts, c, h));
    }
    // phenomena checked by more than one case: the overlaps
    let mut by: BTreeMap<String, Vec<(String, &Row)>> = BTreeMap::new();
    for r in rs {
        let (p, m) = classify(root, r.case);
        by.entry(p).or_default().push((m, r));
    }
    let multi: Vec<_> = by.iter().filter(|(_, v)| v.len() > 1).collect();
    o.push_str(&format!("\n## Phenomena checked by more than one case ({} of {})\n\nThe same physical problem validated with different solvers, models or set-ups. When code under one of them changes, compare the others.\n\n", multi.len(), by.len()));
    o.push_str("| Phenomenon | Model | Case | State | Last result | Version |\n|---|---|---|---|---|---|\n");
    for (p, v) in multi {
        for (m, r) in v {
            let (res, ver) = r.last.map(|l| (l["verdict"].as_str().unwrap_or(""), l["version"].as_str().unwrap_or(""))).unwrap_or(("", ""));
            o.push_str(&format!("| {} | {} | {} | {} | {} | {} |\n", p, m, r.case.id, state(r), res, ver));
        }
    }
    fs::write(root.join("validation").join("STATUS.md"), o).map_err(|e| e.to_string())
}

/// `cargo xtask record <id> --tier T --verdict PASS|FAIL|known gap [--gpu] --note "..."`:
/// put a run that was done by hand (a `cargo test` run, a run on another machine) into the ledger.
pub fn record_cmd(args: &[String]) -> Result<bool, String> {
    let ids = crate::positional(args, &["--tier", "--verdict", "--note"]);
    let tier = Tier::parse(crate::opt(args, "--tier").unwrap_or("standard"))?;
    let verdict = crate::opt(args, "--verdict").ok_or("--verdict PASS|FAIL|known gap is required")?;
    let note = crate::opt(args, "--note").ok_or("--note \"what was run and the key numbers\" is required")?;
    if ids.is_empty() {
        return Err("give one or more case ids".into());
    }
    let summary: Vec<Value> = ids.iter().map(|id| json!({"case": id, "verdict": verdict, "seconds": 0.0, "checks": [], "manual": true})).collect();
    let n = record(&crate::root(), &summary, tier, crate::flag(args, "--gpu"), Some(note))?;
    println!("recorded {n} run(s); `cargo xtask status` refreshes validation/STATUS.md");
    Ok(true)
}
