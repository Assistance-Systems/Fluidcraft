// SPDX-License-Identifier: AGPL-3.0-or-later
//! Groups in folders (STAR-CCM+: New Group, Group By, UnGroup; Fluent: none, its tree is flat).
//! Reports, plots, scenes, stopping criteria, derived parts and a region's boundaries can each
//! name a group; the tree draws a sub-folder per group inside the folder, and a menu moves
//! objects into a group, makes a new one or takes them out. A group only organises the tree:
//! it never changes a run, and an object keeps its name and its path (`reports/Drag force`)
//! whatever group it is in. A group folder has the path `reports/group:Forces` (a region's
//! boundaries: `regions/Tunnel/boundaries/group:Walls`).
//!
//! Commands: `object.group` (the objects of the case's lists) and `setup.group` (boundaries).

use crate::commands::{bad, ApiError, Output};
use crate::session::Session;
use fluidcraft::case::{Case, Kind};
use fluidcraft_case::params::closest;
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

/// What a group folder's last path segment starts with.
pub const PREFIX: &str = "group:";

/// The tree path of group `group` in tree folder `folder` ("reports", "regions/Tunnel/boundaries").
pub fn path(folder: &str, group: &str) -> String {
    format!("{folder}/{PREFIX}{group}")
}

/// The tree folder and group name of a group folder's path.
pub fn parse(p: &str) -> Option<(String, String)> {
    let (folder, last) = p.trim_matches('/').rsplit_once('/')?;
    let g = last.strip_prefix(PREFIX)?;
    (!g.is_empty() && is_group_folder(folder)).then(|| (folder.to_string(), g.to_string()))
}

/// The tree folders that hold groups.
fn is_group_folder(f: &str) -> bool {
    matches!(f, "stopping" | "reports" | "plots" | "scenes" | "derived_parts") || region_of(f).is_some()
}

/// The region of a boundaries folder `regions/<region>/boundaries`.
pub fn region_of(folder: &str) -> Option<&str> {
    folder.strip_prefix("regions/")?.strip_suffix("/boundaries").filter(|r| !r.is_empty() && !r.contains('/'))
}

/// The kind of object that lives in tree folder `folder`.
pub fn kind_of(folder: &str) -> Option<Kind> {
    Some(match folder {
        "stopping" => Kind::Stop,
        "reports" => Kind::Report,
        "plots" => Kind::Monitor,
        "scenes" => Kind::Scene,
        "derived_parts" => Kind::DerivedPart,
        _ => return None,
    })
}

/// The tree folder of a kind of object that can be grouped.
pub fn folder_of(kind: Kind) -> Option<&'static str> {
    Some(match kind {
        Kind::Stop => "stopping",
        Kind::Report => "reports",
        Kind::Monitor => "plots",
        Kind::Scene => "scenes",
        Kind::DerivedPart => "derived_parts",
        _ => return None,
    })
}

/// Every object of tree folder `folder` with its group, in the folder's order.
pub fn entries(case: &Case, folder: &str) -> Vec<(String, Option<String>)> {
    fn of<T>(l: &fluidcraft::case::ObjectList<T>, f: impl Fn(&T) -> (&str, &Option<String>)) -> Vec<(String, Option<String>)> {
        l.0.iter().map(f).map(|(n, g)| (n.to_string(), g.clone())).collect()
    }
    if let Some(r) = region_of(folder) {
        return case.setup.regions.by_name(r).map(|r| of(&r.boundaries, |b| (b.name.as_str(), &b.group))).unwrap_or_default();
    }
    match kind_of(folder) {
        Some(Kind::Stop) => of(&case.stopping, |o| (o.name.as_str(), &o.group)),
        Some(Kind::Report) => of(&case.reports, |o| (o.name.as_str(), &o.group)),
        Some(Kind::Monitor) => of(&case.monitors, |o| (o.name.as_str(), &o.group)),
        Some(Kind::Scene) => of(&case.scenes, |o| (o.name.as_str(), &o.group)),
        Some(Kind::DerivedPart) => of(&case.derived_parts, |o| (o.name.as_str(), &o.group)),
        _ => vec![],
    }
}

/// The groups of tree folder `folder`, in the order of their first object.
pub fn groups(case: &Case, folder: &str) -> Vec<String> {
    let mut v: Vec<String> = vec![];
    for g in entries(case, folder).into_iter().filter_map(|(_, g)| g) {
        if !v.contains(&g) {
            v.push(g);
        }
    }
    v
}

/// The objects of group `group` in tree folder `folder`.
pub fn members(case: &Case, folder: &str, group: &str) -> Vec<String> {
    entries(case, folder).into_iter().filter(|(_, g)| g.as_deref() == Some(group)).map(|(n, _)| n).collect()
}

/// The group of object `name` in tree folder `folder`.
pub fn group_of(case: &Case, folder: &str, name: &str) -> Option<String> {
    entries(case, folder).into_iter().find(|(n, _)| n == name).and_then(|(_, g)| g)
}

/// A group name as it is kept: trimmed; `None` for none (ungroup).
fn clean(g: Option<&str>) -> Result<Option<String>, ApiError> {
    let g = g.map(str::trim).filter(|g| !g.is_empty());
    if let Some(g) = g {
        if g.contains('/') {
            return Err(bad("a group name cannot contain /"));
        }
        if g.chars().count() > 60 {
            return Err(bad("a group name is at most 60 characters"));
        }
    }
    Ok(g.map(str::to_string))
}

/// The first of `new` a group name `base` is free of: "Group", "Group 2", ...
pub fn unique_name(case: &Case, folder: &str, base: &str) -> String {
    let have = groups(case, folder);
    let mut n = 1;
    loop {
        let g = if n == 1 { base.to_string() } else { format!("{base} {n}") };
        if !have.contains(&g) {
            return g;
        }
        n += 1;
    }
}

fn set_all(case: &mut Case, folder: &str, names: &[String], g: Option<String>) -> Result<usize, ApiError> {
    let have: Vec<String> = entries(case, folder).into_iter().map(|(n, _)| n).collect();
    if let Some(n) = names.iter().find(|n| !have.contains(n)) {
        let near = closest(n, have.iter().map(String::as_str)).map(|h| format!("; did you mean \"{h}\"?")).unwrap_or_default();
        return Err(bad(format!("no object named \"{n}\" in {folder}{near}")));
    }
    let mut done = 0;
    macro_rules! each {
        ($list:expr) => {
            for o in $list.0.iter_mut().filter(|o| names.contains(&o.name)) {
                if o.group != g {
                    o.group = g.clone();
                    done += 1;
                }
            }
        };
    }
    if let Some(r) = region_of(folder) {
        let r = case.setup.regions.0.iter_mut().find(|x| x.name == r).ok_or_else(|| bad(format!("no region named \"{r}\"")))?;
        each!(r.boundaries);
        return Ok(done);
    }
    match kind_of(folder) {
        Some(Kind::Stop) => each!(case.stopping),
        Some(Kind::Report) => each!(case.reports),
        Some(Kind::Monitor) => each!(case.monitors),
        Some(Kind::Scene) => each!(case.scenes),
        Some(Kind::DerivedPart) => each!(case.derived_parts),
        _ => return Err(bad(format!("{folder} has no groups"))),
    }
    Ok(done)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ObjectGroup {
    /// The kind of the objects: stop, report, monitor (a plot), scene or derived_part. Meshes, field functions and parameters
    /// have no groups; boundaries are grouped with setup.group.
    pub kind: Kind,
    /// The objects to move, by name.
    pub names: Vec<String>,
    /// The group they go into (made when it is new, one folder in the tree); left out or empty: no group, directly in the folder again (Ungroup).
    #[serde(default)]
    pub group: Option<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SetupGroup {
    /// The region whose boundaries these are.
    pub region: String,
    /// The boundaries to move, by name.
    pub names: Vec<String>,
    /// The group they go into (made when it is new); left out or empty: no group again (Ungroup).
    #[serde(default)]
    pub group: Option<String>,
}

fn result(folder: &str, names: &[String], g: &Option<String>, done: usize) -> Output {
    json!({"folder": folder, "group": g, "names": names, "changed": done, "path": g.as_ref().map(|g| path(folder, g))}).into()
}

/// `object.group`: put objects of the case's lists into a group, or out of it.
pub fn object_group(s: &mut Session, p: ObjectGroup) -> Result<Output, ApiError> {
    let folder = folder_of(p.kind).ok_or_else(|| bad(format!("{:?} objects have no groups: reports, plots, scenes, stopping criteria and derived parts do", p.kind)))?;
    let g = clean(p.group.as_deref())?;
    let done = set_all(&mut s.case, folder, &p.names, g.clone())?;
    Ok(result(folder, &p.names, &g, done))
}

/// `setup.group`: put a region's boundaries into a group, or out of it.
pub fn setup_group(s: &mut Session, p: SetupGroup) -> Result<Output, ApiError> {
    let folder = format!("regions/{}/boundaries", p.region);
    let g = clean(p.group.as_deref())?;
    let done = set_all(&mut s.case, &folder, &p.names, g.clone())?;
    Ok(result(&folder, &p.names, &g, done))
}
