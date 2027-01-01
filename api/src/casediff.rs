// SPDX-License-Identifier: AGPL-3.0-or-later
//! Compare the open case with another case file (STAR-CCM+: Simulation Tree Comparison):
//! `case.diff` lists what differs, setting by setting, with the engine `version.diff` uses
//! ([`crate::recovery::diff`]); `case.take` puts one of the other case's values into the open
//! case. A take is a command like any other: one undo step, a journal entry, and an agent makes
//! it the same way. The other file is only read.

use crate::commands::{bad, io, resolve, ApiError, Output};
use crate::recovery::{diff, Change};
use crate::session::Session;
use fluidcraft::case::Case;
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CaseDiff {
    /// The case file to compare with (*.fluidcraft.toml). Relative paths are taken relative to the open case file's folder.
    pub path: PathBuf,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CaseTake {
    /// The case file to take the value from, as given to case.diff.
    pub path: PathBuf,
    /// The row's `path` in case.diff's `changes`, e.g. "stopping/Max steps/steps" or "reports/Drag force".
    pub change: String,
}

fn load(s: &Session, p: &Path) -> Result<(PathBuf, Case), ApiError> {
    let path = resolve(s, p);
    let mut c = Case::load(&path).map_err(|e| io(format!("{}: {e}", path.display())))?;
    // (a run's copy names the files where they were when it ran)
    crate::runs::move_a_copy(s, &mut c, &path);
    Ok((path, c))
}

fn here(s: &Session) -> Case {
    let mut c = s.case.clone();
    c.sync_setup();
    c
}

/// The open case as a file of its own folder would read it, so that its relative paths
/// (the output folder, a part's file) compare with the other file's, which are read the same way.
fn as_saved(s: &Session) -> Case {
    let text = here(s).to_toml().unwrap_or_default();
    Case::read(&text, s.case_path.as_deref().and_then(Path::parent).filter(|d| !d.as_os_str().is_empty())).unwrap_or_else(|_| here(s))
}

/// What taking a row does, in words.
fn take_text(c: &Change) -> &'static str {
    match c.kind {
        "added" => "Add it to this case",
        "removed" => "Remove it from this case",
        _ => "Set this case's value to the other case's",
    }
}

/// `case.diff`: what differs between the open case and another case file. Each change has
/// `kind` (changed, added = only in the other case, removed = only in this case), `from` (this
/// case's value), `to` (the other case's) and `take`, the command that makes this case's value
/// the other's.
pub fn case_diff(s: &mut Session, p: CaseDiff) -> Result<Output, ApiError> {
    let (path, other) = load(s, &p.path)?;
    let changes = diff(&as_saved(s), &other);
    let rows: Vec<Value> = changes
        .iter()
        .map(|c| {
            let mut r = serde_json::to_value(c).unwrap_or(Value::Null);
            r["only_in"] = json!(match c.kind {
                "added" => "the other case",
                "removed" => "this case",
                _ => "both",
            });
            r["take"] = json!({"command": "case.take", "params": {"path": path, "change": c.path}, "does": take_text(c)});
            r
        })
        .collect();
    Ok(json!({
        "other": path,
        "same": changes.is_empty(),
        "count": changes.len(),
        "summary": changes.iter().map(crate::recovery::describe).collect::<Vec<_>>(),
        "changes": rows,
    })
    .into())
}

/// Go down `rest` in `v`; at the end do what the change says.
fn apply(v: &mut Value, rest: &str, kind: &str, to: Option<&Value>) -> Result<(), String> {
    let leaf = |slot: &mut Value| -> Result<(), String> {
        *slot = to.cloned().ok_or("nothing to take")?;
        Ok(())
    };
    match v {
        Value::Object(m) => {
            // the longest key that is the rest or starts it
            let key = m.keys().filter(|k| rest == k.as_str() || rest.strip_prefix(k.as_str()).is_some_and(|r| r.starts_with('/'))).max_by_key(|k| k.len()).cloned();
            match (key, kind) {
                (Some(k), _) if rest == k => match kind {
                    "removed" => {
                        m.remove(&k);
                        Ok(())
                    }
                    _ => leaf(m.get_mut(&k).unwrap()),
                },
                (Some(k), _) => apply(m.get_mut(&k).unwrap(), &rest[k.len() + 1..], kind, to),
                (None, "added") => {
                    m.insert(rest.to_string(), to.cloned().ok_or("nothing to take")?);
                    Ok(())
                }
                (None, _) => Err(format!("nothing called \"{rest}\" here any more")),
            }
        }
        Value::Array(a) => {
            let named: Vec<Option<String>> = a.iter().map(|x| x.get("name").and_then(Value::as_str).map(str::to_string)).collect();
            let by_name = !a.is_empty() && named.iter().all(Option::is_some);
            // an array of named objects: by name; the others: by position
            let at = if by_name {
                named.iter().position(|n| n.as_deref().is_some_and(|n| rest == n || rest.strip_prefix(n).is_some_and(|r| r.starts_with('/'))))
            } else {
                rest.split('/').next().and_then(|i| i.parse::<usize>().ok()).filter(|i| *i < a.len())
            };
            let name = at.map(|i| if by_name { named[i].clone().unwrap_or_default() } else { i.to_string() });
            match (at, name) {
                (Some(i), Some(n)) if rest == n => match kind {
                    "removed" => {
                        a.remove(i);
                        Ok(())
                    }
                    _ => leaf(&mut a[i]),
                },
                (Some(i), Some(n)) => apply(&mut a[i], &rest[n.len() + 1..], kind, to),
                _ if kind == "added" => {
                    a.push(to.cloned().ok_or("nothing to take")?);
                    Ok(())
                }
                _ => Err(format!("nothing called \"{rest}\" here any more")),
            }
        }
        _ => Err(format!("cannot go into \"{rest}\" here")),
    }
}

macro_rules! section {
    ($v:expr, $name:literal, $ty:ty, $target:expr) => {
        $target = serde_json::from_value::<$ty>($v.get($name).cloned().unwrap_or(Value::Null)).map_err(|e| bad(format!("{}: {e}", $name)))?
    };
}

/// `case.take`: make one value of the open case the other case's. The row is found again in a
/// fresh comparison, so a stale row is refused.
pub fn case_take(s: &mut Session, p: CaseTake) -> Result<Output, ApiError> {
    let (path, other) = load(s, &p.path)?;
    let changes = diff(&as_saved(s), &other);
    let c = changes.iter().find(|c| c.path == p.change).ok_or_else(|| {
        bad(format!("no difference at \"{}\" between this case and {}: case.diff lists them (was it taken already?)", p.change, path.display()))
    })?;
    let mut root = crate::recovery::case_value(&here(s));
    apply(&mut root, &c.path, c.kind, c.to.as_ref()).map_err(bad)?;
    let top = c.path.split('/').next().unwrap_or_default().to_string();
    let cs = &mut s.case;
    match top.as_str() {
        "meshes" => section!(root, "meshes", fluidcraft::case::ObjectList<fluidcraft::case::MeshSpec>, cs.meshes),
        "solver" => section!(root, "solver", fluidcraft::case::SolverSpec, cs.solver),
        "stopping" => section!(root, "stopping", fluidcraft::case::ObjectList<fluidcraft::case::StopCriterion>, cs.stopping),
        "reports" => section!(root, "reports", fluidcraft::case::ObjectList<fluidcraft::case::Report>, cs.reports),
        "monitors" => section!(root, "monitors", fluidcraft::case::ObjectList<fluidcraft::case::Monitor>, cs.monitors),
        "scenes" => section!(root, "scenes", fluidcraft::case::ObjectList<fluidcraft::case::Scene>, cs.scenes),
        "field_functions" => {
            cs.field_functions = serde_json::from_value(root.get("field_functions").cloned().unwrap_or(json!([]))).map_err(|e| bad(format!("field_functions: {e}")))?
        }
        "derived_parts" => cs.derived_parts = serde_json::from_value(root.get("derived_parts").cloned().unwrap_or(json!([]))).map_err(|e| bad(format!("derived_parts: {e}")))?,
        "parameters" => cs.parameters = serde_json::from_value(root.get("parameters").cloned().unwrap_or(json!([]))).map_err(|e| bad(format!("parameters: {e}")))?,
        "bindings" => cs.bindings = serde_json::from_value(root.get("bindings").cloned().unwrap_or(json!([]))).map_err(|e| bad(format!("bindings: {e}")))?,
        "accepted" => cs.accepted = serde_json::from_value(root.get("accepted").cloned().unwrap_or(json!([]))).map_err(|e| bad(format!("accepted: {e}")))?,
        "setup" => section!(root, "setup", fluidcraft_case::setup::Setup, cs.setup),
        "tunnel" => section!(root, "tunnel", fluidcraft::tunnel::TunnelOpts, cs.tunnel),
        other => return Err(bad(format!("\"{other}\" cannot be taken from another case"))),
    }
    s.push_criteria();
    let left = diff(&as_saved(s), &other).len();
    Ok(json!({"taken": p.change, "kind": c.kind, "differences_left": left}).into())
}
