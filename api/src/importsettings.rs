// SPDX-License-Identifier: AGPL-3.0-or-later
//! File > Import settings from a case…: take settings from another case file into the open one,
//! folder by folder (physics, materials, boundaries, mesh settings, solver, stopping criteria,
//! reports, plots, scenes, derived parts), matching objects by name.
//!
//! An object the open case has under the same name gets the other's settings (what it refers to
//! stays its own, as with Paste values); one it lacks is added, with what it refers to and the
//! case lacks (a surface, a report, a derived part) left out. A boundary is matched by name and
//! only ever has its conditions set: its surfaces stay, and a boundary with no match is skipped.
//! The whole import is one undo step, journaled like any command; `case.import_settings_preview`
//! runs the same import and takes it back, so the preview is what the import then does.

use crate::clipboard::{item, merged, prepare};
use crate::commands::{bad, run_inside, state_error, ApiError, Output};
use crate::nodeactions::Target;
use crate::Session;
use fluidcraft::case::Case;
use fluidcraft_case::setup::SetupKind;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::path::PathBuf;

/// The folders of a case that can be imported, in the order the dialog lists them: key and the
/// folder's name.
pub const FOLDERS: [(&str, &str); 10] = [
    ("physics", "Physics"),
    ("materials", "Materials"),
    ("boundaries", "Boundaries"),
    ("mesh", "Mesh settings"),
    ("solver", "Solver"),
    ("stopping", "Stopping criteria"),
    ("reports", "Reports"),
    ("plots", "Plots"),
    ("scenes", "Scenes"),
    ("derived_parts", "Derived parts"),
];

/// The order the folders are imported in: what an object refers to comes before it.
const ORDER: [&str; 10] = ["materials", "physics", "mesh", "solver", "boundaries", "derived_parts", "reports", "stopping", "plots", "scenes"];

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImportParams {
    /// The case file (*.fluidcraft.toml) to take the settings from.
    pub path: PathBuf,
    /// The folders to import: physics, materials, boundaries, mesh (mesh settings), solver,
    /// stopping, reports, plots, scenes, derived_parts. Left out: all of them.
    #[serde(default)]
    pub include: Vec<String>,
    /// How objects are matched: `name` (the only way: an object of this case with the same name).
    #[serde(default, rename = "match")]
    pub matching: Matching,
}

#[derive(Deserialize, JsonSchema, Default, Clone, Copy, PartialEq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum Matching {
    #[default]
    Name,
}

/// What the import did, or would do, with one object of the other case.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub struct Entry {
    /// The folder's key (`boundaries`, `reports`, …).
    pub folder: String,
    /// The object's name in the other case.
    pub name: String,
    /// `replace` (this case has it: it gets the other's settings), `add` or `skip`.
    pub action: String,
    /// As the preview shows it: "Inlet -> Inlet", "Hull -> no match, skipped".
    pub label: String,
    /// Why it was skipped, or what was left out of it.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub note: String,
}

fn entry(folder: &str, name: &str, action: &str, to: &str, note: String) -> Entry {
    let label = match action {
        "skip" => format!("{name} -> {to}, skipped"),
        "add" => format!("{name} -> new"),
        _ => format!("{name} -> {to}"),
    };
    Entry { folder: folder.into(), name: name.into(), action: action.into(), label, note }
}

fn skip(folder: &str, name: &str, why: String) -> Entry {
    let short = if why == "no match" { why.clone() } else { "not imported".into() };
    let mut e = entry(folder, name, "skip", &short, String::new());
    if why != "no match" {
        e.note = why;
    }
    e
}

/// The folder keys asked for, as keys; Err on a word that is none.
fn folders(include: &[String]) -> Result<Vec<&'static str>, String> {
    if include.is_empty() {
        return Ok(ORDER.to_vec());
    }
    let mut v = vec![];
    for w in include {
        let key = w.trim().to_lowercase().replace([' ', '-'], "_");
        let key = if key == "mesh_settings" { "mesh".to_string() } else { key };
        let k = ORDER.iter().find(|k| **k == key).ok_or_else(|| format!("\"{w}\" is not a folder to import: {}", FOLDERS.iter().map(|f| f.0).collect::<Vec<_>>().join(", ")))?;
        if !v.contains(k) {
            v.push(*k);
        }
    }
    v.sort_by_key(|k| ORDER.iter().position(|o| o == k));
    Ok(v)
}

/// Whether a run takes the folder's changes as it goes.
fn live(folder: &str) -> bool {
    matches!(folder, "stopping" | "reports" | "plots" | "scenes" | "derived_parts")
}

/// Run `steps` for one object; when one fails, put the case back as it was and say why.
fn attempt(s: &mut Session, steps: Vec<(String, Value)>) -> Result<(), String> {
    let before = s.snapshot("");
    for (id, p) in steps {
        s.case.sync_setup_parts();
        s.refresh_auto();
        if let Err(e) = run_inside(s, &id, p) {
            s.restore(before);
            return Err(e.message);
        }
    }
    Ok(())
}

/// Import into the session's case; what was done with each object of the other.
pub fn import(s: &mut Session, src: &Case, include: &[&str]) -> Vec<Entry> {
    let mut out = vec![];
    for folder in ORDER.iter().filter(|f| include.contains(f)) {
        match *folder {
            "materials" => materials(s, src, &mut out),
            "physics" => physics(s, src, &mut out),
            "boundaries" => boundaries(s, src, &mut out),
            "solver" => solver(s, src, &mut out),
            other => listed(s, src, other, &mut out),
        }
    }
    out
}

fn materials(s: &mut Session, src: &Case, out: &mut Vec<Entry>) {
    for m in src.setup.materials.iter() {
        let Ok(obj) = serde_json::to_value(m) else { continue };
        let had = s.case.setup.materials.find(&m.name).is_some();
        let (id, action) = if had { ("material.set", "replace") } else { ("material.add", "add") };
        out.push(match attempt(s, vec![(id.into(), json!({"material": obj}))]) {
            Ok(()) => entry("materials", &m.name, action, &m.name, String::new()),
            Err(why) => skip("materials", &m.name, why),
        });
    }
}

fn physics(s: &mut Session, src: &Case, out: &mut Vec<Entry>) {
    for c in src.setup.physics.iter() {
        let Ok(obj) = serde_json::to_value(c) else { continue };
        let had = s.case.setup.physics.find(&c.name).is_some();
        let step = if had {
            let mut p = json!({"name": c.name});
            for k in ["time", "turbulence", "wall_treatment", "phases", "initial", "equation_of_state"] {
                p[k] = obj[k].clone();
            }
            match c.gravity {
                Some(g) => p["gravity"] = json!(g),
                None => p["gravity_off"] = json!(true),
            }
            ("physics.set", p, "replace")
        } else {
            ("physics.add", json!({"physics": obj}), "add")
        };
        out.push(match attempt(s, vec![(step.0.into(), step.1)]) {
            Ok(()) => entry("physics", &c.name, step.2, &c.name, String::new()),
            Err(why) => skip("physics", &c.name, why),
        });
    }
}

/// Boundaries match by name, in the region of the same name when there is one: the matching
/// boundary gets the other's conditions (type and values, turbulence, heat, radiation); its
/// surfaces stay. A boundary of no match is skipped.
fn boundaries(s: &mut Session, src: &Case, out: &mut Vec<Entry>) {
    for r in src.setup.regions.iter() {
        for b in r.boundaries.iter() {
            let from = Target::Setup(SetupKind::Boundary, b.name.clone(), Some(r.name.clone()));
            let region = {
                let has = |reg: &fluidcraft_case::setup::Region| reg.boundaries.find(&b.name).is_some();
                let setup = &s.case.setup;
                setup.regions.by_name(&r.name).filter(|x| has(x)).or_else(|| setup.regions.iter().find(|x| has(x))).map(|x| x.name.clone())
            };
            let Some(region) = region else {
                out.push(skip("boundaries", &b.name, "no match".into()));
                continue;
            };
            let to = Target::Setup(SetupKind::Boundary, b.name.clone(), Some(region.clone()));
            let (Some(new), Some(old)) = (crate::selection::settings(src, &from), crate::selection::settings(&s.case, &to)) else {
                out.push(skip("boundaries", &b.name, "its conditions cannot be read".into()));
                continue;
            };
            let steps: Vec<(String, Value)> = crate::selection::commands(&to, &old, new).into_iter().map(|c| (c["command"].as_str().unwrap_or_default().to_string(), c["params"].clone())).collect();
            out.push(match attempt(s, steps) {
                Ok(()) => entry("boundaries", &b.name, "replace", &b.name, String::new()),
                Err(why) => skip("boundaries", &b.name, why),
            });
        }
    }
}

fn solver(s: &mut Session, src: &Case, out: &mut Vec<Entry>) {
    let Ok(mut method) = serde_json::to_value(&src.solver.method) else { return };
    // a turbulence model that FluidCraft picked for that case is no pick of yours in this one
    let picked = |p: &fluidcraft_case::setup::Continuum| p.turbulence_choice.as_ref().map_or(p.turbulence != fluidcraft_case::setup::Turbulence::KOmegaSst, |c| c.locked);
    if let (Some(m), false) = (method.as_object_mut(), src.setup.physics.iter().any(picked)) {
        m.remove("turbulence");
    }
    let step = if s.case.solver.method == src.solver.method { vec![] } else { vec![("solver.set".to_string(), json!({"method": method}))] };
    out.push(match attempt(s, step) {
        Ok(()) => entry("solver", "Solver", "replace", "Solver", String::new()),
        Err(why) => skip("solver", "Solver", why),
    });
}

/// The folders of the case's lists: the object of the same name gets the other's settings, a new
/// one is added.
fn listed(s: &mut Session, src: &Case, folder: &str, out: &mut Vec<Entry>) {
    let (list, names): (&str, Vec<String>) = match folder {
        "mesh" => ("meshes", src.meshes.iter().map(|x| x.name.clone()).collect()),
        "stopping" => ("stopping", src.stopping.iter().map(|x| x.name.clone()).collect()),
        "reports" => ("reports", src.reports.iter().map(|x| x.name.clone()).collect()),
        "plots" => ("plots", src.monitors.iter().map(|x| x.name.clone()).collect()),
        "scenes" => ("scenes", src.scenes.iter().map(|x| x.name.clone()).collect()),
        "derived_parts" => ("derived_parts", src.derived_parts.iter().map(|x| x.name.clone()).collect()),
        _ => return,
    };
    for name in names {
        let path = format!("{list}/{name}");
        let clip = match item(src, &path) {
            Ok(c) => c,
            Err(why) => {
                out.push(skip(folder, &name, why));
                continue;
            }
        };
        let own = item(&s.case, &path).ok();
        let mut dropped = vec![];
        let step = match &own {
            Some(own) => {
                let Some(kind) = crate::clipboard::case_kind(&clip.kind) else { continue };
                Ok((("object.set".to_string(), json!({"kind": kind, "name": name, "object": merged(&clip.object, &own.object)})), "replace"))
            }
            None => prepare(&s.case, &clip, None, &mut dropped).map(|(id, p)| ((id.to_string(), p), "add")),
        };
        out.push(match step {
            Ok((step, action)) => match attempt(s, vec![step]) {
                Ok(()) => entry(folder, &name, action, &name, dropped.iter().map(|d| format!("{} left out: {}", d.what, d.why)).collect::<Vec<_>>().join("; ")),
                Err(why) => skip(folder, &name, why),
            },
            Err(why) => skip(folder, &name, why),
        });
    }
}

fn load(s: &Session, path: &std::path::Path) -> Result<Case, ApiError> {
    let path = crate::commands::resolve(s, path);
    Case::load(&path).map_err(|e| bad(format!("{}: {e}", path.display())))
}

pub fn import_command(s: &mut Session, p: ImportParams) -> Result<Output, ApiError> {
    let keys = folders(&p.include).map_err(bad)?;
    let src = load(s, &p.path)?;
    if s.running() {
        if let Some(f) = keys.iter().find(|f| !live(f)) {
            return Err(state_error(format!("a run is going: the {} folder is imported when it stops", FOLDERS.iter().find(|x| x.0 == *f).map_or(*f, |x| x.1))));
        }
    }
    let done = import(s, &src, &keys);
    if !done.iter().any(|e| e.action != "skip") {
        let why = done.iter().find_map(|e| (!e.note.is_empty()).then(|| format!("{}: {}", e.name, e.note))).unwrap_or_else(|| "nothing in the chosen folders matches this case".into());
        return Err(bad(format!("nothing imported: {why}")));
    }
    let n = done.iter().filter(|e| e.action != "skip").count();
    Ok(json!({"imported": n, "skipped": done.len() - n, "entries": done, "issues": crate::commands::issues(s)}).into())
}

pub fn preview_command(s: &mut Session, p: ImportParams) -> Result<Output, ApiError> {
    let keys = folders(&p.include).map_err(bad)?;
    let src = load(s, &p.path)?;
    let live_only = s.running();
    let before = s.snapshot("");
    let done = import(s, &src, &keys);
    s.restore(before);
    let blocked: Vec<&str> = if live_only { keys.iter().copied().filter(|f| !live(f)).collect() } else { vec![] };
    Ok(json!({"entries": done, "folders": FOLDERS.iter().map(|(k, n)| json!({"key": k, "name": n, "count": folder_count(&src, k)})).collect::<Vec<_>>(), "blocked_by_run": blocked}).into())
}

/// How many objects of the folder the other case has.
fn folder_count(c: &Case, key: &str) -> usize {
    match key {
        "materials" => c.setup.materials.len(),
        "physics" => c.setup.physics.len(),
        "boundaries" => c.setup.regions.iter().map(|r| r.boundaries.len()).sum(),
        "mesh" => c.meshes.len(),
        "solver" => 1,
        "stopping" => c.stopping.len(),
        "reports" => c.reports.len(),
        "plots" => c.monitors.len(),
        "scenes" => c.scenes.len(),
        "derived_parts" => c.derived_parts.len(),
        _ => 0,
    }
}
