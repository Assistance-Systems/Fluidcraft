// SPDX-License-Identifier: AGPL-3.0-or-later
//! Part surface operations and feature curves (STAR-CCM+: Geometry > Parts > part > Surfaces:
//! Rename, Split by Angle, Split Non-Contiguous, Combine, Fill Holes; feature curves). Each operation is
//! kept on the part ([`fluidcraft::surfaceops::SurfaceOp`]) and replayed whenever the part is
//! made, so a re-import of its file keeps them. What names the surfaces (boundaries, bodies,
//! reports, panels, noise sources, mesh surface controls, scenes) follows.

use crate::commands::{bad, cmd, stl_part, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft::parts::{auto_feature_angle, Part};
use fluidcraft::surfaceops::{self as ops, SurfaceOp};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};
use std::path::Path;

pub fn commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "part.surface.rename",
            false,
            "Rename a surface of a part (STAR-CCM+: Surfaces > Rename). Kept on the part and replayed after every re-import of its file. Boundaries, bodies, reports and the rest that name the surface follow. A name that is another surface's joins the two. The case's one STL part becomes a part of its own first, as with part.set.",
            rename,
        ),
        cmd(
            "part.surface.split",
            false,
            "Split a surface of a part (STAR-CCM+: Surfaces > Split by Angle / Split Non-Contiguous). `by` angle (the default: cut where neighbouring triangles' normals differ by more than `angle_deg`, 89 when left out; `use_feature_angle` takes the part's feature angle instead) or apart (the pieces that touch each other by no edge). The pieces are named <surface>_1, <surface>_2, ... and the boundaries and bodies that had the surface take all of them. Kept on the part and replayed after a re-import. part.surface.preview counts the pieces first.",
            split,
        ),
        cmd(
            "part.surface.combine",
            false,
            "Combine surfaces of a part into one named `into` (STAR-CCM+: Surfaces > Combine). Boundaries, bodies and reports that named any of them name the combined surface. Kept on the part and replayed after a re-import.",
            combine,
        ),
        cmd(
            "part.surface.close_openings",
            false,
            "Put a flat lid on each opening of a part, for a flow inside it (STAR-CCM+: Fill Holes and Extract Volume): the ends of a pipe, the ports of a valve or a tank. An opening is a hole in a flat face (the end of a pipe, the face of a flange) or the free edge of a sheet; bolt holes and other small ones are left. Each lid is a surface of the part, \"Opening 1\", \"Opening 2\" (or `name` 1, `name` 2), from low x to high x, then y, then z, and part.surface.rename names it. With the fluid inside the parts (region.set, domain {\"fluid\": \"inside\"}, which closes the openings itself) the lids become the case's inlet and outlets; the flow around the part sees a closed body. `remove` true takes the lids off. Kept on the part and replayed after every re-import of its file.",
            close_openings,
        ),
        cmd(
            "part.surface.preview",
            true,
            "How many pieces a split of a surface would make, without splitting it (the Preview of Split by Angle): `by` angle (with `angle_deg`, 89 when left out, or `use_feature_angle`) or apart.",
            preview,
        ),
        cmd(
            "part.feature_angle",
            false,
            "Set a part's feature angle in degrees, the angle between neighbouring triangles' normals above which their edge is a feature edge (a sharp edge of the part): automatic 30. Give `angle_deg` to set it, `reset` to let FluidCraft choose again. Returns the value, why it is what it is, and how many feature edges and curves it makes.",
            feature_angle,
        ),
        cmd(
            "part.feature_curves",
            true,
            "A part's feature curves (STAR-CCM+: feature curves of a part): its sharp edges (neighbouring triangles' normals differ by more than the part's feature angle, or `angle_deg`) and its open edges, as the number of edges and curves and the polylines (points in metres, the first `max_curves` curves, 200 when left out).",
            feature_curves,
        ),
    ]
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Rename {
    /// The part's name, as parts.list gives it.
    pub part: String,
    /// The surface's name without the part's name (`Surface`, `wing`).
    pub from: String,
    pub to: String,
}

/// How a surface is split.
#[derive(Deserialize, JsonSchema, Clone, Copy, Debug, Default, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SplitBy {
    /// By the angle between neighbouring triangles.
    #[default]
    Angle,
    /// Into the pieces that touch each other by no edge.
    Apart,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Split {
    /// The part's name, as parts.list gives it.
    pub part: String,
    /// The surface's name without the part's name.
    pub surface: String,
    #[serde(default)]
    pub by: SplitBy,
    /// For `angle`: degrees, 89 when left out.
    #[serde(default)]
    pub angle_deg: Option<f64>,
    /// For `angle`: the part's feature angle instead of `angle_deg`.
    #[serde(default)]
    pub use_feature_angle: bool,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Combine {
    pub part: String,
    /// Two or more surfaces, without the part's name.
    pub surfaces: Vec<String>,
    /// The name of the combined surface.
    pub into: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CloseOpenings {
    /// The part's name, as parts.list gives it.
    pub part: String,
    /// What the lids are called, each with its number after it (`Opening` when left out).
    #[serde(default)]
    pub name: Option<String>,
    /// Take the lids off again.
    #[serde(default)]
    pub remove: bool,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FeatureAngle {
    pub part: String,
    /// Degrees, between 1 and 179.
    #[serde(default)]
    pub angle_deg: Option<f64>,
    /// Let FluidCraft choose (30 degrees) again.
    #[serde(default)]
    pub reset: bool,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FeatureCurves {
    pub part: String,
    /// Degrees instead of the part's feature angle.
    #[serde(default)]
    pub angle_deg: Option<f64>,
    /// How many curves to give (200 when left out).
    #[serde(default)]
    pub max_curves: Option<usize>,
}

/// The part `name` as it is now, and its place in the case's parts: a part of the wind tunnel, or
/// the case's one STL part as a part of its own (with what to tell about that).
/// What to tell about the case's STL part becoming a part of its own: the words, the part, and the surfaces its setup part had.
type Kept = (String, Part, Option<Vec<String>>);

fn find(s: &Session, name: &str) -> Result<(Vec<Part>, usize, Option<Kept>), ApiError> {
    let mut parts = s.case.tunnel.parts.clone();
    if let Some(i) = parts.iter().position(|p| p.name == name) {
        return Ok((parts, i, None));
    }
    if !parts.is_empty() {
        let names: Vec<&str> = parts.iter().map(|p| p.name.as_str()).collect();
        return Err(bad(format!("there is no part \"{name}\"; the parts are {}", names.join(", "))));
    }
    let stl = s.case.tunnel.stl.clone();
    let own = crate::commands::stl_part_name_of(&s.case);
    if stl.as_os_str().is_empty() || own != name {
        return Err(bad(match s.case.setup.parts.by_name(name) {
            Some(_) => format!("part \"{name}\" is read from its own file by the case's setup: its surfaces are those of the file"),
            None if stl.as_os_str().is_empty() => format!("there is no part \"{name}\": the case has no part (geometry.import imports one, parts.add adds one)"),
            None => format!("there is no part \"{name}\": the case's part is \"{own}\""),
        }));
    }
    crate::commands::stl_part_placeable(&s.case).map_err(bad)?;
    let kept = stl_part(name, &stl, s.case.tunnel.scale);
    let was = s.case.setup.parts.by_name(name).map(|p| p.surfaces.clone());
    parts.push(kept.clone());
    Ok((parts, 0, Some((format!("the case's STL part {} is a part of its own now, \"{name}\"", stl.display()), kept, was))))
}

/// The part's surfaces as its operations make them, with the inside of one whose openings are closed.
fn made(p: &Part) -> Result<fluidcraft::parts::Surface, ApiError> {
    p.whole(Path::new(".")).map_err(bad)
}

/// The one surface of the case's STL part under both of its names, when they differ: the one its
/// setup gave it (`surface`, whatever the file's solid is called) and the one the part made from
/// the file gives it (the solid's name, `Surface` for a solid without one).
fn alias(was: Option<&[String]>, k: &Part) -> Option<(String, String)> {
    let (Some([from]), Ok(names)) = (was, k.surface_names(Path::new("."))) else { return None };
    match names.as_slice() {
        [to] if to != from => Some((from.clone(), to.clone())),
        _ => None,
    }
}

/// The name part `part` has for the surface `surface`, which is what the setup calls it: the
/// setup's `surface` of the case's one STL part is the file's one solid. Every other name is its
/// own.
fn own_surface(s: &Session, part: &str, surface: &str) -> String {
    match find(s, part) {
        Ok((_, _, Some((_, k, was)))) => match alias(was.as_deref(), &k) {
            Some((from, to)) if from == surface => to,
            _ => surface.to_string(),
        },
        _ => surface.to_string(),
    }
}

/// What the surface names of a list become: each name in `map` is replaced by its list, and a
/// name that comes twice is kept once.
fn rewrite(list: &mut Vec<String>, head: &str, map: &[(String, Vec<String>)]) -> bool {
    let before = list.clone();
    let mut out: Vec<String> = vec![];
    for x in list.iter() {
        let to: Vec<String> = match x.strip_prefix(head).and_then(|n| map.iter().find(|(o, _)| o == n)) {
            Some((_, to)) => to.iter().map(|n| format!("{head}{n}")).collect(),
            None => vec![x.clone()],
        };
        for t in to {
            if !out.contains(&t) {
                out.push(t);
            }
        }
    }
    *list = out;
    *list != before
}

/// Point everything that names a surface of part `part` (`map`: old name to the names that
/// take its place, without the part's name) at the new names.
fn follow(case: &mut fluidcraft::case::Case, part: &str, map: &[(String, Vec<String>)]) {
    use fluidcraft::case::{MeshKind, PolySource};
    let head = format!("{part}/");
    for r in case.reports.0.iter_mut() {
        rewrite(&mut r.surfaces, &head, map);
    }
    let s = &mut case.setup;
    for r in s.regions.0.iter_mut() {
        for b in r.boundaries.0.iter_mut() {
            rewrite(&mut b.surfaces, &head, map);
        }
    }
    for b in s.bodies.0.iter_mut() {
        rewrite(&mut b.surfaces, &head, map);
    }
    for p in s.panels.0.iter_mut() {
        rewrite(&mut p.surfaces, &head, map);
    }
    if let Some(a) = s.acoustics.as_mut() {
        for x in a.sources.iter_mut() {
            if let fluidcraft_case::acoustics::SourceShape::Walls { surfaces } = &mut x.shape {
                rewrite(surfaces, &head, map);
            }
        }
    }
    for m in case.meshes.0.iter_mut() {
        if let MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } = &mut m.kind {
            for c in controls.surfaces.iter_mut() {
                rewrite(&mut c.surfaces, &head, map);
            }
        }
    }
    // a scene names one surface where a surface is renamed or combined; a split one it names
    // is left for the pieces to be picked
    let one = |n: &str| -> Option<String> {
        let rest = n.strip_prefix(&head)?;
        let (_, to) = map.iter().find(|(o, _)| o == rest)?;
        (to.len() == 1).then(|| format!("{head}{}", to[0]))
    };
    for sc in case.scenes.0.iter_mut() {
        if let fluidcraft::case::SceneKind::Field(f) = &mut sc.kind {
            f.rename_surfaces(&one);
        }
    }
}

/// Put `op` on the part `name`: check it makes sense now, make the surfaces again, let what names
/// them follow (`map`: what each name the operation changes becomes), and keep it on the part.
fn run(s: &mut Session, name: &str, op: SurfaceOp, map: impl Fn(&[String], &[String]) -> Vec<(String, Vec<String>)>) -> Result<Output, ApiError> {
    let (mut parts, i, kept) = find(s, name)?;
    let before = made(&parts[i])?;
    let head = format!("{name}/");
    let mut after = before.clone();
    op.apply(&head, &mut after).map_err(|e| bad(format!("part \"{name}\": {e}")))?;
    let strip = |g: &[String]| g.iter().map(|x| x.strip_prefix(&head).unwrap_or(x).to_string()).collect::<Vec<_>>();
    let (old_names, new_names) = (strip(&before.groups), strip(&after.groups));
    parts[i].surface_ops.push(op.clone());
    let backup = s.case.clone();
    // the case's one STL part: its setup names the one surface `surface`, the part names it after
    // the file's solid; what names it takes the part's name first, then follows the operation
    if let Some((_, k, was)) = &kept {
        if let Some((from, to)) = alias(was.as_deref(), k) {
            follow(&mut s.case, name, &[(from.clone(), vec![to.clone()])]);
            s.case.rename_surface(&format!("{name}/{from}"), &format!("{name}/{to}"));
        }
    }
    // the case's own references follow first, so the setup finds the names it has
    let mapped = map(&old_names, &new_names);
    follow(&mut s.case, name, &mapped);
    let old_parts = s.case.tunnel.parts.clone();
    if let Err(e) = crate::commands::set_parts_pub(s, parts.clone()) {
        s.case = backup;
        s.case.tunnel.parts = old_parts;
        return Err(e);
    }
    let part = &parts[i];
    let surfaces: Vec<String> = made(part)?.groups.iter().map(|x| x.strip_prefix(&head).unwrap_or(x).to_string()).collect();
    let mut out = json!({"part": name, "operation": op, "surfaces": surfaces, "changed": mapped.iter().map(|(o, n)| json!({"from": o, "to": n})).collect::<Vec<_>>(),
        "node": format!("geometry/parts/{name}")});
    if let Some((note, ..)) = kept {
        out["note"] = json!(note);
    }
    Ok(out.into())
}

fn rename(s: &mut Session, p: Rename) -> Result<Output, ApiError> {
    let from = own_surface(s, &p.part, &p.from);
    if from == p.to {
        return Err(bad("the surface has that name already"));
    }
    let to = p.to.clone();
    let part = p.part.clone();
    let mut out = run(s, &p.part, SurfaceOp::Rename { from: from.clone(), to: p.to.clone() }, move |_, _| vec![(from.clone(), vec![to.clone()])])?;
    out.json["node"] = json!(format!("geometry/parts/{part}/surfaces/{}", p.to));
    Ok(out)
}

fn angle_of(s: &Session, part: &str, angle: Option<f64>, feature: bool) -> Result<f64, ApiError> {
    let a = if feature {
        let (parts, i, _) = find(s, part)?;
        parts[i].feature_angle.value
    } else {
        angle.unwrap_or(ops::SPLIT_ANGLE_DEG)
    };
    if !(a.is_finite() && a > 0.0 && a < 180.0) {
        return Err(bad("the angle must be between 0 and 180 degrees"));
    }
    Ok(a)
}

fn split(s: &mut Session, p: Split) -> Result<Output, ApiError> {
    let surface = own_surface(s, &p.part, &p.surface);
    let (op, angle) = match p.by {
        SplitBy::Angle => {
            let a = angle_of(s, &p.part, p.angle_deg, p.use_feature_angle)?;
            (SurfaceOp::SplitByAngle { surface: surface.clone(), angle_deg: a }, Some(a))
        }
        SplitBy::Apart => (SurfaceOp::SplitApart { surface: surface.clone() }, None),
    };
    // one piece: nothing to keep
    let (parts, i, _) = find(s, &p.part)?;
    let n = ops::split_count(&format!("{}/", p.part), &made(&parts[i])?, &surface, angle).map_err(|e| bad(format!("part \"{}\": {e}", p.part)))?;
    if n < 2 {
        return Ok(json!({"part": p.part, "pieces": 1, "changed": [], "note": "the surface is one piece at this angle: nothing was split"}).into());
    }
    let mut out = run(s, &p.part, op, move |old, new| {
        // the pieces are the names that are new, or the surface's own (the first piece is named so)
        let pieces: Vec<String> = new.iter().filter(|n| !old.contains(n)).cloned().collect();
        vec![(surface.clone(), pieces)]
    })?;
    out.json["pieces"] = json!(n);
    if let Some(first) = out.json["changed"][0]["to"][0].as_str().map(str::to_string) {
        out.json["node"] = json!(format!("geometry/parts/{}/surfaces/{first}", p.part));
    }
    Ok(out)
}

fn combine(s: &mut Session, p: Combine) -> Result<Output, ApiError> {
    if p.surfaces.len() < 2 {
        return Err(bad("give two or more surfaces to combine"));
    }
    let surfaces: Vec<String> = p.surfaces.iter().map(|x| own_surface(s, &p.part, x)).collect();
    let (from, into) = (surfaces.clone(), p.into.clone());
    let (part, name) = (p.part.clone(), p.into.clone());
    let mut out = run(s, &p.part, SurfaceOp::Combine { surfaces, into: p.into }, move |_, _| from.iter().map(|f| (f.clone(), vec![into.clone()])).collect())?;
    out.json["node"] = json!(format!("geometry/parts/{part}/surfaces/{name}"));
    Ok(out)
}

fn close_openings(s: &mut Session, p: CloseOpenings) -> Result<Output, ApiError> {
    if p.remove {
        if p.name.is_some() {
            return Err(bad("give a name for the lids or remove, not both"));
        }
        return open_again(s, &p.part);
    }
    let name = p.name.unwrap_or_else(|| SurfaceOp::OPENING.into());
    let mut out = run(s, &p.part, SurfaceOp::CloseOpenings { name }, |_, _| vec![])?;
    let part = s.case.tunnel.parts.iter().find(|x| x.name == p.part).cloned();
    let made = part.map_or_else(|| Err("the part is gone".to_string()), |x| fluidcraft::inside::inside(std::slice::from_ref(&x), Path::new("."))).map_err(bad)?;
    let head = format!("{}/", p.part);
    let lids = made.openings();
    out.json["openings"] = lids
        .iter()
        .map(|o| json!({"surface": o.name.strip_prefix(&head).unwrap_or(&o.name), "centre_m": o.centre, "normal_out": o.normal, "area_m2": o.area, "hydraulic_diameter_m": o.diameter}))
        .collect();
    out.json["volume_m3"] = json!(made.volume);
    if lids.is_empty() {
        out.json["note"] = json!("its hollow has no opening: it is closed all round");
    }
    if !s.case.fluid_inside() {
        out.json["next"] = json!("region.set with domain {\"fluid\": \"inside\"} puts the fluid inside the parts; the lids then are its inlet and outlets");
    }
    Ok(out)
}

/// Take the lids off part `name`, with the operations on it after them that make no sense without.
fn open_again(s: &mut Session, name: &str) -> Result<Output, ApiError> {
    let (mut parts, i, _) = find(s, name)?;
    let ops = std::mem::take(&mut parts[i].surface_ops);
    let Some(k) = ops.iter().position(|o| matches!(o, SurfaceOp::CloseOpenings { .. })) else {
        return Err(bad(format!("part \"{name}\" has no lids to take off")));
    };
    let head = format!("{name}/");
    let lids: Vec<String> = Part { surface_ops: ops.clone(), ..parts[i].clone() }.whole(Path::new(".")).map_err(bad)?.openings();
    parts[i].surface_ops = ops[..k].to_vec();
    let mut left = made(&parts[i])?;
    parts[i].surface_ops.extend(ops[k + 1..].iter().filter(|o| o.apply(&head, &mut left).is_ok()).cloned());
    crate::commands::set_parts_pub(s, parts)?;
    // the case's own inlet and outlet follow the openings; what you made on them is told
    s.case.sync_setup();
    let names = |l: &[String]| l.iter().any(|x| lids.contains(x) && !left.groups.contains(x));
    let mut on: Vec<String> = s.case.reports.iter().filter(|r| names(&r.surfaces)).map(|r| format!("report \"{}\"", r.name)).collect();
    on.extend(s.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).filter(|b| names(&b.surfaces)).map(|b| format!("boundary \"{}\"", b.name)));
    let mut out = json!({"part": name, "removed": lids.iter().map(|l| l.strip_prefix(&head).unwrap_or(l)).collect::<Vec<_>>(), "node": format!("geometry/parts/{name}"),
        "surfaces": left.groups.iter().map(|x| x.strip_prefix(&head).unwrap_or(x)).collect::<Vec<_>>()});
    if !on.is_empty() {
        out["warning"] = json!(format!("{} still name{} a lid that is gone: change or delete {}", on.join(", "), if on.len() == 1 { "s" } else { "" }, if on.len() == 1 { "it" } else { "them" }));
    }
    Ok(out.into())
}

fn preview(s: &mut Session, p: Split) -> Result<Output, ApiError> {
    let (parts, i, _) = find(s, &p.part)?;
    let surface = made(&parts[i])?;
    let angle = match p.by {
        SplitBy::Angle => Some(angle_of(s, &p.part, p.angle_deg, p.use_feature_angle)?),
        SplitBy::Apart => None,
    };
    let n = ops::split_count(&format!("{}/", p.part), &surface, &own_surface(s, &p.part, &p.surface), angle).map_err(|e| bad(format!("part \"{}\": {e}", p.part)))?;
    Ok(json!({"part": p.part, "surface": p.surface, "pieces": n, "angle_deg": angle}).into())
}

fn feature_json(part: &Part, angle: f64, max_curves: usize) -> Result<Value, ApiError> {
    let surface = made(part)?;
    let curves = ops::feature_curves(&surface, angle);
    let edges: usize = curves.iter().map(|c| c.len().saturating_sub(1)).sum();
    let length: f64 = curves.iter().flat_map(|c| c.windows(2)).map(|w| (0..3).map(|a| (w[1][a] - w[0][a]).powi(2)).sum::<f64>().sqrt()).sum();
    let shown: Vec<&Vec<[f64; 3]>> = curves.iter().take(max_curves).collect();
    Ok(json!({"part": part.name, "angle_deg": angle, "edges": edges, "curves": curves.len(), "length_m": length, "polylines": shown, "truncated": curves.len() > shown.len()}))
}

fn feature_curves(s: &mut Session, p: FeatureCurves) -> Result<Output, ApiError> {
    let (parts, i, _) = find(s, &p.part)?;
    let angle = p.angle_deg.unwrap_or(parts[i].feature_angle.value);
    if !(angle.is_finite() && angle > 0.0 && angle < 180.0) {
        return Err(bad("the angle must be between 0 and 180 degrees"));
    }
    Ok(feature_json(&parts[i], angle, p.max_curves.unwrap_or(200))?.into())
}

fn feature_angle(s: &mut Session, p: FeatureAngle) -> Result<Output, ApiError> {
    let (mut parts, i, kept) = find(s, &p.part)?;
    match (p.angle_deg, p.reset) {
        (Some(_), true) => return Err(bad("give angle_deg or reset, not both")),
        (None, false) => return Err(bad("give angle_deg to set the feature angle, or reset to let FluidCraft choose")),
        (Some(a), false) => {
            if !(a.is_finite() && (1.0..=179.0).contains(&a)) {
                return Err(bad("the feature angle must be between 1 and 179 degrees"));
            }
            parts[i].feature_angle.set(a);
        }
        (None, true) => parts[i].feature_angle = auto_feature_angle(),
    }
    let part = parts[i].clone();
    crate::commands::set_parts_pub(s, parts)?;
    let mut out = feature_json(&part, part.feature_angle.value, 0)?;
    out["explain"] = json!(part.feature_angle.explain("feature angle"));
    out["automatic"] = json!(part.feature_angle.is_auto());
    if let Some((note, ..)) = kept {
        out["note"] = json!(note);
    }
    Ok(out.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rewrite_replaces_names_and_keeps_each_once() {
        let mut l = vec!["P/a".to_string(), "P/b".into(), "Q/a".into()];
        assert!(rewrite(&mut l, "P/", &[("a".into(), vec!["a_1".into(), "a_2".into()])]));
        assert_eq!(l, ["P/a_1", "P/a_2", "P/b", "Q/a"]);
        assert!(rewrite(&mut l, "P/", &[("a_1".into(), vec!["x".into()]), ("a_2".into(), vec!["x".into()])]));
        assert_eq!(l, ["P/x", "P/b", "Q/a"]);
    }
}
