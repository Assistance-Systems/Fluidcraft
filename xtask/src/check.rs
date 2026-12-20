// SPDX-License-Identifier: AGPL-3.0-or-later
//! `cargo xtask check`: the local quality gates (roadmap WP-VAL-12).
//!
//! 1. GitHub workflows start only by hand (`workflow_dispatch`), never on push, PR or tag.
//! 2. Every crate carries the AGPL licence.
//! 3. Tests per crate, with time and count.
//! 4. Clippy: `-D warnings` on the crates in `clippy_strict` (quality.toml), warning count for the rest.
//! 5. rustfmt on the crates in `fmt_strict` (max_width = 180).
//! 6. The validation suite at the quick tier.

use crate::case::{self, Tier};
use serde::Deserialize;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

#[derive(Deserialize, Default)]
struct Quality {
    #[serde(default)]
    clippy_strict: Vec<String>,
    #[serde(default)]
    fmt_strict: Vec<String>,
    #[serde(default)]
    slow: Vec<String>,
}

struct Gate {
    name: String,
    ok: bool,
    /// failures that do not block (reported only)
    soft: bool,
    detail: String,
}

pub fn main(args: &[String]) -> Result<bool, String> {
    let root = crate::root();
    let fast = crate::flag(args, "--fast");
    let q: Quality = toml::from_str(&fs::read_to_string(root.join("quality.toml")).unwrap_or_default()).map_err(|e| format!("quality.toml: {e}"))?;
    let crates = workspace_crates(&root)?;
    let mut gates = Vec::new();

    gates.push(workflows_are_manual(&root));
    gates.push(licences(&root, &crates));

    for (name, _) in &crates {
        if fast && q.slow.contains(name) {
            gates.push(Gate { name: format!("tests {name}"), ok: true, soft: true, detail: "skipped (--fast)".into() });
            continue;
        }
        gates.push(tests(&root, name));
    }

    for (name, dir) in &crates {
        gates.push(clippy(&root, name, dir, q.clippy_strict.contains(name)));
    }
    for (name, dir) in &crates {
        if q.fmt_strict.contains(name) {
            gates.push(rustfmt(name, dir));
        }
    }
    if !fast {
        gates.push(cmd_gate(&root, "build with GPU support", &["build", "--release", "--workspace", "--features", "fluidcraft/gpu"]));
    }

    let mut ok = print(&gates);
    if !crate::flag(args, "--no-validate") {
        let cases = case::load_all()?;
        let refs: Vec<&case::Case> = cases.iter().collect();
        let out = crate::validate::run_cases(&refs, Tier::Quick, false, false, true)?;
        ok &= out.iter().all(|o| o.verdict != crate::validate::Verdict::Fail);
        let _ = crate::ledger::status(&[]);
    }
    println!("\n{}", if ok { "quality gates: PASS" } else { "quality gates: FAIL" });
    Ok(ok)
}

fn print(gates: &[Gate]) -> bool {
    println!("\n══ quality gates ══");
    let mut ok = true;
    for g in gates {
        let mark = match (g.ok, g.soft) {
            (true, _) => "ok  ",
            (false, true) => "warn",
            (false, false) => "FAIL",
        };
        if !g.ok && !g.soft {
            ok = false;
        }
        println!("  {mark} {:<34} {}", g.name, g.detail);
    }
    ok
}

/// (package name, directory) for every workspace member.
fn workspace_crates(root: &Path) -> Result<Vec<(String, PathBuf)>, String> {
    let ws: toml::Table = toml::from_str(&fs::read_to_string(root.join("Cargo.toml")).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let members = ws["workspace"]["members"].as_array().ok_or("workspace.members missing")?;
    let mut out = Vec::new();
    for m in members {
        let dir = root.join(m.as_str().unwrap_or("."));
        let t: toml::Table = toml::from_str(&fs::read_to_string(dir.join("Cargo.toml")).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
        let name = t["package"]["name"].as_str().unwrap_or("?").to_string();
        out.push((name, dir));
    }
    Ok(out)
}

/// The project's rule: nothing builds on GitHub unless started by hand.
fn workflows_are_manual(root: &Path) -> Gate {
    let dir = root.join(".github").join("workflows");
    let mut bad = Vec::new();
    let mut n = 0;
    if let Ok(rd) = fs::read_dir(&dir) {
        for e in rd.flatten() {
            let p = e.path();
            if !matches!(p.extension().and_then(|x| x.to_str()), Some("yml" | "yaml")) {
                continue;
            }
            n += 1;
            let s = fs::read_to_string(&p).unwrap_or_default();
            let triggers = top_level_on(&s);
            let others: Vec<&String> = triggers.iter().filter(|t| t.as_str() != "workflow_dispatch").collect();
            if triggers.is_empty() || !others.is_empty() {
                bad.push(format!("{} (on: {})", p.file_name().unwrap().to_string_lossy(), triggers.join(", ")));
            }
        }
    }
    Gate {
        name: "workflows start only by hand".into(),
        ok: bad.is_empty(),
        soft: false,
        detail: if bad.is_empty() { format!("{n} workflows, all workflow_dispatch") } else { format!("automatic triggers in {}", bad.join("; ")) },
    }
}

/// Trigger names under the top-level `on:` key of a workflow (block or inline form).
fn top_level_on(yaml: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut inside = false;
    for line in yaml.lines() {
        let code = line.split('#').next().unwrap_or("");
        if code.trim().is_empty() {
            continue;
        }
        let indent = code.len() - code.trim_start().len();
        let t = code.trim();
        if indent == 0 {
            inside = false;
            if let Some(rest) = t.strip_prefix("on:").or_else(|| t.strip_prefix("\"on\":")).or_else(|| t.strip_prefix("'on':")) {
                let rest = rest.trim();
                if rest.is_empty() {
                    inside = true;
                } else {
                    // on: push | on: [push, pull_request] | on: { ... }
                    for w in rest.trim_matches(|c| c == '[' || c == ']' || c == '{' || c == '}').split(',') {
                        let w = w.split(':').next().unwrap_or("").trim();
                        if !w.is_empty() {
                            out.push(w.to_string());
                        }
                    }
                }
            }
        } else if inside && indent == 2 {
            if let Some(k) = t.split(':').next() {
                out.push(k.trim().trim_start_matches("- ").to_string());
            }
        }
    }
    out
}

fn licences(root: &Path, crates: &[(String, PathBuf)]) -> Gate {
    let ws = fs::read_to_string(root.join("Cargo.toml")).unwrap_or_default();
    let mut bad = Vec::new();
    if !ws.contains("license = \"AGPL-3.0-or-later\"") {
        bad.push("workspace".to_string());
    }
    for (name, dir) in crates {
        let s = fs::read_to_string(dir.join("Cargo.toml")).unwrap_or_default();
        if !(s.contains("license.workspace = true") || s.contains("license = \"AGPL-3.0-or-later\"")) {
            bad.push(name.clone());
        }
    }
    Gate {
        name: "AGPL-3.0-or-later on every crate".into(),
        ok: bad.is_empty(),
        soft: false,
        detail: if bad.is_empty() { format!("{} crates", crates.len()) } else { format!("missing in {}", bad.join(", ")) },
    }
}

fn tests(root: &Path, name: &str) -> Gate {
    let t0 = Instant::now();
    // every test binary runs, so the gate lists every failing test, not only the first binary's
    let out = Command::new(env!("CARGO")).current_dir(root).args(["test", "--release", "--no-fail-fast", "-p", name]).output();
    let secs = t0.elapsed().as_secs_f64();
    match out {
        Ok(o) => {
            let text = String::from_utf8_lossy(&o.stdout);
            let (mut passed, mut failed, mut ignored) = (0, 0, 0);
            for l in text.lines().filter(|l| l.starts_with("test result:")) {
                let num = |key: &str| -> usize { l.split(';').find(|p| p.contains(key)).and_then(|p| p.split_whitespace().rev().nth(1)).and_then(|n| n.parse().ok()).unwrap_or(0) };
                passed += num(" passed");
                failed += num(" failed");
                ignored += num(" ignored");
            }
            let failing: Vec<&str> = text.lines().filter(|l| l.starts_with("test ") && l.ends_with("FAILED")).collect();
            let mut detail = format!("{passed} passed, {failed} failed, {ignored} ignored in {secs:.0} s");
            if !failing.is_empty() {
                detail.push_str(&format!(": {}", failing.join("; ")));
            } else if !o.status.success() {
                let err = String::from_utf8_lossy(&o.stderr);
                let last = err.lines().filter(|l| l.contains("error")).take(3).collect::<Vec<_>>().join(" | ");
                detail.push_str(&format!(": did not build or run: {last}"));
            }
            Gate { name: format!("tests {name}"), ok: o.status.success(), soft: false, detail }
        }
        Err(e) => Gate { name: format!("tests {name}"), ok: false, soft: false, detail: e.to_string() },
    }
}

fn clippy(root: &Path, name: &str, dir: &Path, strict: bool) -> Gate {
    // diagnostics are attributed to a crate by file path: the root crate owns src/, tests/,
    // examples/ and benches/ at the top, every other crate its own directory
    let rel = dir.strip_prefix(root).unwrap_or(dir).to_string_lossy().replace('\\', "/");
    let owns = |path: &str| -> bool {
        let path = path.replace('\\', "/");
        if rel.is_empty() || rel == "." {
            ["src/", "tests/", "examples/", "benches/", "build.rs"].iter().any(|p| path.starts_with(p))
        } else {
            path.starts_with(&format!("{rel}/"))
        }
    };
    // No `-- -D warnings`: it would also turn the warnings of path dependencies (other
    // workspace crates) into errors. Strict means: zero diagnostics in this crate's own files.
    let args = ["clippy", "--release", "-p", name, "--all-targets", "--message-format=short"];
    let out = Command::new(env!("CARGO")).current_dir(root).args(args).output();
    match out {
        Ok(o) => {
            let err = String::from_utf8_lossy(&o.stderr);
            // only this crate's own diagnostics (path dependencies are counted on their own)
            let warnings = err.lines().filter(|l| (l.contains(": warning:") || l.contains(": error:")) && owns(l.split(':').next().unwrap_or(""))).count();
            let ok = o.status.success() && (!strict || warnings == 0);
            let label = if strict { "clippy, no warnings" } else { "clippy (report only)" };
            let detail = if o.status.success() { format!("{warnings} diagnostics") } else { format!("{warnings} diagnostics, failed") };
            Gate { name: format!("{label} {name}"), ok: ok && (strict || warnings == 0), soft: !strict && o.status.success(), detail }
        }
        Err(e) => Gate { name: format!("clippy {name}"), ok: false, soft: !strict, detail: format!("{e} (is clippy installed? rustup component add clippy)") },
    }
}

fn rustfmt(name: &str, dir: &Path) -> Gate {
    let mut files = Vec::new();
    collect_rs(dir, &mut files);
    let mut cmd = Command::new("rustfmt");
    cmd.args(["--check", "--edition", "2021", "--config", "max_width=180,use_small_heuristics=Max"]).args(&files);
    match cmd.output() {
        Ok(o) => {
            let diffs = String::from_utf8_lossy(&o.stdout).lines().filter(|l| l.starts_with("Diff in")).count();
            Gate {
                name: format!("rustfmt {name}"),
                ok: o.status.success(),
                soft: false,
                detail: if o.status.success() { format!("{} files formatted", files.len()) } else { format!("{diffs} hunks differ: run rustfmt with the same config on {name}") },
            }
        }
        Err(e) => Gate { name: format!("rustfmt {name}"), ok: false, soft: true, detail: format!("{e} (rustup component add rustfmt)") },
    }
}

fn collect_rs(dir: &Path, out: &mut Vec<PathBuf>) {
    if let Ok(rd) = fs::read_dir(dir) {
        for e in rd.flatten() {
            let p = e.path();
            let n = e.file_name().to_string_lossy().to_string();
            if p.is_dir() && n != "target" && !n.starts_with('.') {
                // the root crate's directory holds the other crates: don't descend into them
                if !p.join("Cargo.toml").exists() {
                    collect_rs(&p, out);
                }
            } else if n.ends_with(".rs") {
                out.push(p);
            }
        }
    }
}

fn cmd_gate(root: &Path, name: &str, args: &[&str]) -> Gate {
    let t0 = Instant::now();
    let out = Command::new(env!("CARGO")).current_dir(root).args(args).output();
    let secs = t0.elapsed().as_secs_f64();
    match out {
        Ok(o) => Gate { name: name.into(), ok: o.status.success(), soft: false, detail: format!("{:.0} s{}", secs, if o.status.success() { "" } else { ", failed" }) },
        Err(e) => Gate { name: name.into(), ok: false, soft: false, detail: e.to_string() },
    }
}

#[cfg(test)]
mod tests {
    use super::top_level_on;

    #[test]
    fn reads_workflow_triggers() {
        assert_eq!(top_level_on("name: CI\non:\n  workflow_dispatch:\njobs:\n  a:\n"), vec!["workflow_dispatch"]);
        assert_eq!(top_level_on("on:\n  workflow_dispatch:\n  push:\n    branches: [main]\n"), vec!["workflow_dispatch", "push"]);
        assert_eq!(top_level_on("on: [push, pull_request]\n"), vec!["push", "pull_request"]);
        assert_eq!(top_level_on("on: workflow_dispatch\n"), vec!["workflow_dispatch"]);
        // a nested `on:` (e.g. inside a step) is not a trigger
        assert!(top_level_on("jobs:\n  a:\n    on: push\n").is_empty());
    }
}
