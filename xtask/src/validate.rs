// SPDX-License-Identifier: AGPL-3.0-or-later
//! `cargo xtask validate`: run cases, compare every metric with its tolerance, report.

use crate::case::{self, Case, Check, RunnerKind, Status, Tier};
use serde_json::{json, Value};
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Verdict {
    Pass,
    Fail,
    /// failed, but the check (or the whole case) is informational
    Known,
    Skipped,
}

impl Verdict {
    fn label(self) -> &'static str {
        match self {
            Verdict::Pass => "PASS",
            Verdict::Fail => "FAIL",
            Verdict::Known => "known gap",
            Verdict::Skipped => "skipped",
        }
    }
}

struct Line {
    verdict: Verdict,
    text: String,
}

pub struct CaseOutcome {
    pub id: String,
    pub verdict: Verdict,
    pub seconds: f64,
    lines: Vec<Line>,
}

pub fn main(args: &[String]) -> Result<bool, String> {
    let cases = case::load_all()?;
    if crate::flag(args, "--list") {
        for c in &cases {
            let runs: Vec<String> = c.runs.iter().map(|r| format!("{}:{}", r.grid, r.tier.name())).collect();
            println!("{:<28} {:<14} {:<6} {}  [{}]", c.id, c.status.label(), c.solver, c.title, runs.join(" "));
        }
        return Ok(true);
    }
    let tier = Tier::parse(crate::opt(args, "--tier").unwrap_or("quick"))?;
    let names = crate::positional(args, &["--tier"]);
    let selected = named(cases, &names)?;
    let selected: Vec<&Case> = selected.iter().collect();
    // the ledger says of a case that it passed at a tier, which a few of its runs cannot tell
    let in_part = names.iter().any(|n| n.contains(':'));
    let record = crate::flag(args, "--record");
    if record && in_part {
        println!("single runs of a case are not recorded: name whole cases for that");
    }
    // naming a case runs it even if all its runs are above the tier: use its cheapest runs
    let outcomes = run_cases(&selected, tier, !names.is_empty(), crate::flag(args, "--gpu"), record && !in_part)?;
    Ok(outcomes.iter().all(|o| o.verdict != Verdict::Fail))
}

/// The cases that `names` ask for: all of them without any, a case by its id, and one run of a case by `id:run`, which
/// is then run at every tier.
fn named(cases: Vec<Case>, names: &[String]) -> Result<Vec<Case>, String> {
    if names.is_empty() {
        return Ok(cases);
    }
    for name in names {
        let (id, run) = name.split_once(':').unwrap_or((name, ""));
        let Some(c) = cases.iter().find(|c| c.id == id) else {
            return Err(format!("no case '{id}' in validation/ (see `cargo xtask validate --list`)"));
        };
        if name.contains(':') && !c.runs.iter().any(|r| r.grid == run) {
            let runs: Vec<&str> = c.runs.iter().map(|r| r.grid.as_str()).collect();
            return Err(format!("the case '{id}' has no run '{run}', only {}", runs.join(", ")));
        }
    }
    let asked = |name: &str| names.iter().any(|n| n == name);
    let of_case = |mut c: Case| {
        let whole = asked(&c.id);
        c.runs.retain_mut(|r| {
            let alone = asked(&format!("{}:{}", c.id, r.grid));
            if alone {
                r.tier = Tier::Quick;
            }
            whole || alone
        });
        (whole || !c.runs.is_empty()).then_some(c)
    };
    Ok(cases.into_iter().filter_map(of_case).collect())
}

pub fn run_cases(cases: &[&Case], tier: Tier, named: bool, gpu: bool, record: bool) -> Result<Vec<CaseOutcome>, String> {
    let root = crate::root();
    let needs_bin = cases.iter().any(|c| c.runner == RunnerKind::Fluidcraft);
    if needs_bin {
        build_solver(&root, gpu)?;
    }
    let scratch = root.join("target").join("validation");
    let _ = fs::create_dir_all(&scratch);
    let mut outcomes = Vec::new();
    for c in cases {
        let t = if named { tier.max(c.min_tier()) } else { tier };
        let o = run_case(c, t, gpu, &root, &scratch, record)?;
        print_outcome(&o);
        outcomes.push(o);
    }
    println!("\n══ validation summary (tier {}) ══", tier.name());
    for o in &outcomes {
        println!("  {:<10} {:<28} {:>7.1} s", o.verdict.label(), o.id, o.seconds);
    }
    let fails = outcomes.iter().filter(|o| o.verdict == Verdict::Fail).count();
    println!("  {} cases, {} failed. Details: target/validation/summary.json", outcomes.len(), fails);
    let summary: Vec<Value> = outcomes.iter().map(outcome_json).collect();
    let _ = fs::write(scratch.join("summary.json"), serde_json::to_string_pretty(&summary).unwrap());
    if record {
        let n = crate::ledger::record(&root, &summary, tier, gpu, None)?;
        println!("  recorded {n} new run(s) in results/validation_runs.jsonl (unchanged repeats are not written twice)");
    }
    Ok(outcomes)
}

fn build_solver(root: &Path, gpu: bool) -> Result<(), String> {
    let mut cmd = Command::new(env!("CARGO"));
    cmd.current_dir(root).args(["build", "--release", "-p", "fluidcraft", "--bin", "fluidcraft"]);
    if gpu {
        cmd.args(["--features", "gpu"]);
    }
    println!("building the solver (release{}) ...", if gpu { ", gpu" } else { "" });
    let st = cmd.status().map_err(|e| e.to_string())?;
    if !st.success() {
        return Err("cargo build of the solver failed".into());
    }
    Ok(())
}

/// Where cargo puts what it builds: `CARGO_TARGET_DIR` (or `CARGO_BUILD_TARGET_DIR`) when set,
/// relative to the workspace as the build runs there, else `<workspace>/target`.
fn target_dir(root: &Path) -> PathBuf {
    ["CARGO_TARGET_DIR", "CARGO_BUILD_TARGET_DIR"].iter().filter_map(std::env::var_os).find(|d| !d.is_empty()).map_or_else(|| root.join("target"), |d| root.join(d))
}

fn run_case(c: &Case, tier: Tier, gpu: bool, root: &Path, scratch: &Path, record: bool) -> Result<CaseOutcome, String> {
    let t0 = Instant::now();
    let mut lines = Vec::new();
    println!("\n── {}: {}", c.id, c.title);
    if let Some(p) = &c.problem {
        lines.push(Line { verdict: Verdict::Fail, text: p.clone() });
        return Ok(CaseOutcome { id: c.id.clone(), verdict: Verdict::Fail, seconds: 0.0, lines });
    }
    // tolerances.toml and reference.csv of a cargo-test case are read by the test itself
    let (tol, refs) = if c.runner == RunnerKind::Fluidcraft { (c.tolerances()?, c.references()?) } else { (Default::default(), vec![]) };
    let informational_case = c.status == Status::NotValidated;
    let mut results: Vec<(String, Value)> = Vec::new(); // (grid, jsonl line)
    let mut ran_grids = Vec::new();
    for r in &c.runs {
        if r.tier > tier {
            continue;
        }
        if r.gpu && !gpu {
            lines.push(Line { verdict: Verdict::Skipped, text: format!("run {}: needs --gpu", r.grid) });
            continue;
        }
        ran_grids.push(r.grid.clone());
        match c.runner {
            RunnerKind::Fluidcraft => {
                let dir = scratch.join(&c.id).join(&r.grid);
                let _ = fs::remove_dir_all(&dir);
                fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
                let bin = target_dir(root).join("release").join(format!("fluidcraft{}", std::env::consts::EXE_SUFFIX));
                let mut args = r.args.clone();
                if r.gpu {
                    args.push("--gpu".into());
                }
                println!("   run {:<10} fluidcraft {}", r.grid, args.join(" "));
                let log = fs::File::create(dir.join("log.txt")).map_err(|e| e.to_string())?;
                let st = Command::new(&bin).current_dir(&dir).args(&args).stdout(log.try_clone().unwrap()).stderr(log).status().map_err(|e| format!("{}: {e}", bin.display()))?;
                if !st.success() {
                    lines.push(Line { verdict: Verdict::Fail, text: format!("run {}: solver exited with {st}; log: {}", r.grid, dir.join("log.txt").display()) });
                    continue;
                }
                let jl = dir.join("results").join("validation.jsonl");
                let s = fs::read_to_string(&jl).unwrap_or_default();
                let mut n = 0;
                for l in s.lines().filter(|l| !l.trim().is_empty()) {
                    let v: Value = serde_json::from_str(l).map_err(|e| format!("{}: {e}", jl.display()))?;
                    results.push((r.grid.clone(), v));
                    n += 1;
                }
                if n == 0 {
                    lines.push(Line { verdict: Verdict::Fail, text: format!("run {}: wrote no results", r.grid) });
                }
                if record {
                    let f = root.join("results").join("validation.jsonl");
                    let mut w = OpenOptions::new().create(true).append(true).open(&f).map_err(|e| e.to_string())?;
                    w.write_all(s.as_bytes()).map_err(|e| e.to_string())?;
                }
            }
            RunnerKind::CargoTest => {
                let mut cmd = Command::new(env!("CARGO"));
                cmd.current_dir(root).args(["test", "--release", "-p", r.package.as_deref().unwrap(), "--test", r.test.as_deref().unwrap()]);
                if r.gpu {
                    cmd.args(["--features", "gpu"]);
                }
                if let Some(f) = &r.filter {
                    cmd.arg(f);
                }
                cmd.args(["--", "--nocapture"]);
                if r.ignored {
                    cmd.arg("--ignored");
                }
                let dir = scratch.join(&c.id).join(&r.grid);
                let _ = fs::create_dir_all(&dir);
                println!("   run {:<10} cargo test -p {} --test {} {}", r.grid, r.package.as_deref().unwrap(), r.test.as_deref().unwrap(), r.filter.as_deref().unwrap_or(""));
                let out = cmd.output().map_err(|e| e.to_string())?;
                let mut log = out.stdout.clone();
                log.extend_from_slice(&out.stderr);
                let _ = fs::write(dir.join("log.txt"), &log);
                let text = String::from_utf8_lossy(&out.stdout);
                numbers(&c.id, &text).iter().for_each(|l| println!("       {l}"));
                // a filter that matches nothing passes vacuously: refuse that
                let ran = text.lines().any(|l| l.starts_with("test result: ok. ") && !l.starts_with("test result: ok. 0 passed"));
                let v = if out.status.success() && ran {
                    Verdict::Pass
                } else if informational_case {
                    Verdict::Known
                } else {
                    Verdict::Fail
                };
                let why = if out.status.success() && !ran { " (no test matched the filter)" } else { "" };
                lines.push(Line { verdict: v, text: format!("run {}: test assertions{why}; log: {}", r.grid, dir.join("log.txt").display()) });
            }
        }
    }
    if ran_grids.is_empty() {
        lines.push(Line { verdict: Verdict::Skipped, text: format!("no run at tier {} or below", tier.name()) });
    }

    // checks
    for chk in &tol.checks {
        if let Some(g) = &chk.grid {
            if !ran_grids.contains(g) {
                continue;
            }
        }
        let matching: Vec<&(String, Value)> = results.iter().filter(|(g, v)| applies(chk, g, v)).collect();
        if matching.is_empty() {
            if c.runner == RunnerKind::Fluidcraft && !ran_grids.is_empty() && chk.grid.is_some() {
                lines.push(Line {
                    verdict: Verdict::Fail,
                    text: format!("{}: no result matched this check (grid {:?}, case {:?}, when {:?})", chk.metric, chk.grid, chk.case, chk.when),
                });
            }
            continue;
        }
        for (g, v) in matching {
            let (ok, msg) = evaluate(chk, v);
            let verdict = match (ok, chk.informational || informational_case) {
                (true, _) => Verdict::Pass,
                (false, true) => Verdict::Known,
                (false, false) => Verdict::Fail,
            };
            let case_name = v["case"].as_str().unwrap_or("?");
            let note = if !ok && !chk.note.is_empty() { format!("  ({})", chk.note) } else { String::new() };
            lines.push(Line { verdict, text: format!("{g:<8} {case_name:<22} {:<16} {msg}{note}", chk.metric) });
        }
    }

    // parity between two runs
    for p in &tol.parity {
        if !p.grids.iter().all(|g| ran_grids.contains(g)) {
            continue;
        }
        let get = |g: &str| results.iter().find(|(rg, v)| rg == g && v["metrics"].get(&p.metric).is_some()).and_then(|(_, v)| v["metrics"][&p.metric]["value"].as_f64());
        let (a, b) = (get(&p.grids[0]), get(&p.grids[1]));
        let (verdict, text) = match (a, b) {
            (Some(a), Some(b)) => {
                let d = (a - b).abs() / a.abs().max(1e-300);
                let ok = d <= p.max_rel_diff;
                let note = if !ok && !p.note.is_empty() { format!("  ({})", p.note) } else { String::new() };
                (
                    if ok {
                        Verdict::Pass
                    } else if p.informational || informational_case {
                        Verdict::Known
                    } else {
                        Verdict::Fail
                    },
                    format!("parity {} {} vs {}: {a:.8} / {b:.8}, rel. diff {d:.2e} (limit {:.1e}){note}", p.metric, p.grids[0], p.grids[1], p.max_rel_diff),
                )
            }
            _ => (Verdict::Fail, format!("parity {}: metric missing in {} or {}", p.metric, p.grids[0], p.grids[1])),
        };
        lines.push(Line { verdict, text });
    }

    // observed order of convergence
    for o in &tol.order {
        if !o.grids.iter().all(|g| ran_grids.contains(g)) {
            continue;
        }
        let mut errs = Vec::new();
        for g in &o.grids {
            let e = results.iter().find(|(rg, v)| rg == g && v["metrics"].get(&o.metric).is_some() && when_matches(&o.when, v)).and_then(|(_, v)| {
                if o.of == "value" {
                    v["metrics"][&o.metric]["value"].as_f64()
                } else {
                    v["metrics"][&o.metric]["error_pct"].as_f64()
                }
            });
            errs.push(e.map(f64::abs));
        }
        let text_grids = o.grids.join(" → ");
        let (verdict, text) = if errs.iter().all(Option::is_some) {
            let e: Vec<f64> = errs.into_iter().flatten().collect();
            let orders: Vec<f64> = e.windows(2).map(|w| (w[0] / w[1]).ln() / o.ratio.ln()).collect();
            let last = *orders.last().unwrap();
            let ok = last >= o.min_order;
            let note = if !ok && !o.note.is_empty() { format!("  ({})", o.note) } else { String::new() };
            let es: Vec<String> = e.iter().map(|x| format!("{x:.3e}")).collect();
            let os: Vec<String> = orders.iter().map(|x| format!("{x:.2}")).collect();
            (
                if ok {
                    Verdict::Pass
                } else if o.informational || informational_case {
                    Verdict::Known
                } else {
                    Verdict::Fail
                },
                format!("order {} over {text_grids}: errors {} → observed order {} (min {}){note}", o.metric, es.join(", "), os.join(", "), o.min_order),
            )
        } else {
            (Verdict::Fail, format!("order {}: metric missing on one of {text_grids}", o.metric))
        };
        lines.push(Line { verdict, text });
    }

    // reference integrity: the reference the solver reports must equal reference.csv
    for (_, v) in &results {
        let case_name = v["case"].as_str().unwrap_or("");
        if let Some(m) = v["metrics"].as_object() {
            for (name, mv) in m {
                let Some(solver_ref) = mv["reference"].as_f64() else { continue };
                match refs.iter().find(|r| (r.case == case_name || r.case == "*") && &r.metric == name) {
                    Some(r) if ((r.value - solver_ref) / r.value).abs() > 1e-6 => lines.push(Line {
                        verdict: Verdict::Fail,
                        text: format!("{case_name}/{name}: solver reference {solver_ref} differs from reference.csv {} ({})", r.value, r.source),
                    }),
                    Some(r) => {
                        // the band too, where both sides give one
                        let band = (mv["band"][0].as_f64(), mv["band"][1].as_f64());
                        if let ((Some(lo), Some(hi)), Some(rlo), Some(rhi)) = (band, r.lo, r.hi) {
                            if (lo - rlo).abs() > 1e-6 * rlo.abs().max(1e-12) || (hi - rhi).abs() > 1e-6 * rhi.abs().max(1e-12) {
                                lines.push(Line {
                                    verdict: Verdict::Fail,
                                    text: format!("{case_name}/{name}: solver band [{lo}, {hi}] differs from reference.csv [{rlo}, {rhi}] ({})", r.source),
                                });
                            }
                        }
                    }
                    None => lines.push(Line {
                        verdict: Verdict::Fail,
                        text: format!("{case_name}/{name}: the solver reports reference {solver_ref}, but reference.csv has no row with its source"),
                    }),
                }
            }
        }
    }

    let verdict = if lines.iter().any(|l| l.verdict == Verdict::Fail) {
        Verdict::Fail
    } else if lines.iter().any(|l| l.verdict == Verdict::Pass) {
        Verdict::Pass
    } else if lines.iter().any(|l| l.verdict == Verdict::Known) {
        Verdict::Known
    } else {
        Verdict::Skipped
    };
    Ok(CaseOutcome { id: c.id.clone(), verdict, seconds: t0.elapsed().as_secs_f64(), lines })
}

/// The numbers that the tests of the case `id` found, out of all that they print: the lines that a test names its case in front of,
/// and the lines farther in that go on from such a line.
fn numbers<'a>(id: &str, printed: &'a str) -> Vec<&'a str> {
    let mut goes_on = false;
    let mut its = |l: &&str| {
        goes_on = l.starts_with(id) || (goes_on && l.starts_with("    "));
        goes_on
    };
    printed.lines().filter(|l| its(l)).collect()
}

fn applies(chk: &Check, grid: &str, v: &Value) -> bool {
    if let Some(g) = &chk.grid {
        if g != grid {
            return false;
        }
    }
    if let Some(c) = &chk.case {
        if v["case"].as_str() != Some(c.as_str()) {
            return false;
        }
    }
    when_matches(&chk.when, v) && v["metrics"].get(&chk.metric).is_some()
}

fn when_matches(when: &std::collections::BTreeMap<String, toml::Value>, v: &Value) -> bool {
    for (k, want) in when {
        let have = &v["params"][k];
        let same = match want {
            toml::Value::Integer(i) => have.as_f64() == Some(*i as f64),
            toml::Value::Float(f) => have.as_f64().is_some_and(|h| (h - f).abs() <= 1e-9 * f.abs().max(1.0)),
            toml::Value::String(s) => have.as_str() == Some(s.as_str()),
            toml::Value::Boolean(b) => have.as_bool() == Some(*b) || have.as_f64() == Some(if *b { 1.0 } else { 0.0 }),
            _ => false,
        };
        // an absent key matches `false`/0 (e.g. gpu = 0 when the run was on the CPU)
        let absent_default = have.is_null() && matches!(want, toml::Value::Boolean(false) | toml::Value::Integer(0));
        if !same && !absent_default {
            return false;
        }
    }
    true
}

fn evaluate(chk: &Check, v: &Value) -> (bool, String) {
    let m = &v["metrics"][&chk.metric];
    let Some(value) = m["value"].as_f64() else {
        return (false, "metric has no value".into());
    };
    let mut ok = true;
    let mut parts = vec![format!("{value:.6}")];
    if let Some(lim) = chk.max_abs_error_pct {
        match m["error_pct"].as_f64() {
            Some(e) => {
                ok &= e.abs() <= lim;
                parts.push(format!("error {e:+.3} % (limit ±{lim} %)"));
            }
            None => {
                ok = false;
                parts.push("no reference to compute the error".into());
            }
        }
    }
    if let Some(lim) = chk.max_abs {
        ok &= value.abs() <= lim;
        parts.push(format!("|value| ≤ {lim}"));
    }
    if let Some(lo) = chk.min {
        ok &= value >= lo;
        parts.push(format!("≥ {lo}"));
    }
    if let Some(hi) = chk.max {
        ok &= value <= hi;
        parts.push(format!("≤ {hi}"));
    }
    if chk.in_reference_band {
        match (m["band"][0].as_f64(), m["band"][1].as_f64()) {
            (Some(lo), Some(hi)) => {
                ok &= value >= lo && value <= hi;
                parts.push(format!("in band [{lo}, {hi}]"));
            }
            _ => {
                ok = false;
                parts.push("no reference band".into());
            }
        }
    }
    (ok, parts.join(", "))
}

fn print_outcome(o: &CaseOutcome) {
    for l in &o.lines {
        let mark = match l.verdict {
            Verdict::Pass => "ok  ",
            Verdict::Fail => "FAIL",
            Verdict::Known => "gap ",
            Verdict::Skipped => "skip",
        };
        println!("   {mark} {}", l.text);
    }
    println!("   => {} ({:.1} s)", o.verdict.label(), o.seconds);
}

fn outcome_json(o: &CaseOutcome) -> Value {
    json!({
        "case": o.id,
        "verdict": o.verdict.label(),
        "seconds": (o.seconds * 10.0).round() / 10.0,
        "checks": o.lines.iter().map(|l| json!({"verdict": l.verdict.label(), "detail": l.text})).collect::<Vec<_>>(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_case_shows_the_numbers_that_its_tests_print() {
        let printed = "running 1 test\n    Finished in no time\nlbm-car 25 degrees: C_D 0.27\n    of it the nose 0.08\n    of it the base 0.06\ntest a_car ... ok\n    more\nlbm-car 35 degrees: C_D 0.30\n";
        let shown = numbers("lbm-car", printed);
        assert_eq!(shown, ["lbm-car 25 degrees: C_D 0.27", "    of it the nose 0.08", "    of it the base 0.06", "lbm-car 35 degrees: C_D 0.30"]);
    }

    /// A case is asked for by its id, one of its runs by `id:run` whatever its tier, and a name that is not there says what is.
    #[test]
    fn a_single_run_of_a_case_can_be_asked_for() {
        let ask = |names: &[&str]| named(case::load_all().unwrap(), &names.iter().map(|n| n.to_string()).collect::<Vec<_>>());
        let grids = |c: &Case, tier: Tier| c.runs.iter().filter(|r| r.tier <= tier).map(|r| r.grid.clone()).collect::<Vec<_>>();

        let one = ask(&["fv-propeller-p4119:blade-217152"]).unwrap();
        assert!(one.len() == 1 && grids(&one[0], Tier::Quick) == ["blade-217152"]);
        // beside the whole case it is run with what the tier asks for
        let both = ask(&["fv-propeller-p4119:blade-217152", "fv-propeller-p4119"]).unwrap();
        assert!(both.len() == 1 && grids(&both[0], Tier::Quick) == ["blade-15608", "blade-217152"]);

        assert_eq!(ask(&[]).unwrap().len(), case::load_all().unwrap().len());
        let wrong = ask(&["fv-propeller-p4119:blade-1"]).err().unwrap();
        assert!(wrong.contains("no run 'blade-1'") && wrong.contains("blade-15608, blade-74324"), "{wrong}");
        assert!(ask(&["fv-no-such-case:blade-1"]).err().unwrap().contains("no case 'fv-no-such-case'"));
    }
}
