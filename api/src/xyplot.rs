// SPDX-License-Identifier: AGPL-3.0-or-later
//! XY plots ([`fluidcraft::case::XyPlot`]): fields on line probes, derived surfaces (section
//! planes, isosurfaces, …) and boundaries against the distance along a line or X, Y or Z, from
//! the flow as it is or from saved time steps of a run, a series for each field on each part
//! (and each step). STAR-CCM+: XY plot; Fluent: Solution XY Plot. `plot.data`, `plot.render` and
//! `plot.export` take them as they take monitor plots, and Studio draws them in a plot tab.
//!
//! A line probe gives its points from its start; a surface or a boundary gives its vertices,
//! with the field's values smoothed from the cells round them, in order along the horizontal
//! axis (Fluent: Order Points).

use crate::session::Session;
use fluidcraft::case::{Case, Monitor, XyAxis, XyPlot};
use fluidcraft_case::scene::{FieldRef, PartShape};
use fluidcraft_post::scene::{part_values, Built, Geometry, Parts};
use fluidcraft_post::{Evaluator, FieldSet, Values};
use fluidcraft_report::model::{Plot, Series};
use std::sync::Arc;

/// The field sets an XY plot reads, oldest first: each of its saved steps from run `run` (the
/// session's run when None, or with none the latest stored run, as in a case opened again), or
/// without steps the flow as it is now (the session's run or the saved state it opened, else the
/// latest saved fields of the case's runs; with `run` that run's latest saved fields).
pub fn sources(s: &Session, xy: &XyPlot, run: Option<u32>) -> Result<Vec<Arc<FieldSet>>, String> {
    if xy.steps.is_empty() {
        return match run {
            Some(n) => s.load_fields(n, None).map(|f| vec![f]),
            None => s.fields().or_else(|e| fluidcraft_case::results::list(&s.output_dir()).iter().rev().find_map(|(n, _)| s.load_fields(*n, None).ok()).ok_or(e)).map(|f| vec![f]),
        };
    }
    let n = run_of(s, run).ok_or("the plot's steps are saved steps of a run: run the case first (with Save fields every …), or give run (results.list)")?;
    xy.steps.iter().map(|k| s.load_fields(n, Some(*k))).collect()
}

/// The run whose saved steps an XY plot reads: `run`, the session's run, or the latest stored run.
fn run_of(s: &Session, run: Option<u32>) -> Option<u32> {
    run.or_else(|| s.run_dir.as_ref().and_then(|d| d.file_name()?.to_str()?.parse().ok())).or_else(|| fluidcraft_case::results::list(&s.output_dir()).last().map(|r| r.0))
}

/// The time steps (and times, s) whose fields the run an XY plot reads has saved, oldest first.
pub fn saved_steps(s: &Session) -> Vec<(u64, f64)> {
    let Some(dir) = run_of(s, None).and_then(|n| crate::fields::run_folder(&s.output_dir(), n).ok()) else { return vec![] };
    fluidcraft_case::results::read_manifest(&dir).map(|m| m.post.iter().map(|h| (h.step, h.time)).collect()).unwrap_or_default()
}

/// The plot of XY plot `m` of `case` from `sets` (as [`sources`] gives them), with notes on what
/// could not be drawn (a part the flow does not reach). Err when `m` is not an XY plot.
pub fn plot(case: &Case, m: &Monitor, sets: &[Arc<FieldSet>]) -> Result<(Plot, Vec<String>), String> {
    plot_with(case, m, sets, &crate::scenes::part_meshes(case), &crate::scenes::part_geometry(case))
}

/// [`plot`] with the derived parts' triangles from files and the part's triangles (for lattice
/// zones) read already, as Studio keeps them.
pub fn plot_with(case: &Case, m: &Monitor, sets: &[Arc<FieldSet>], meshes: &[Geometry], geometry: &[Geometry]) -> Result<(Plot, Vec<String>), String> {
    let xy = m.xy.as_ref().ok_or_else(|| format!("plot \"{}\" is not an XY plot", m.name))?;
    let functions = crate::scenes::functions(case);
    let defs = crate::scenes::derived_parts(case);
    let mut series = vec![];
    let mut notes = vec![];
    // the parts' names in the series only when there are several, the steps' when there are
    let (many_parts, many_steps) = (xy.parts.len() > 1, sets.len() > 1);
    for set in sets {
        let ev = Evaluator::new(set, &functions);
        for part in &xy.parts {
            for field in &xy.fields {
                let mut name = field.label();
                if many_parts {
                    name = format!("{name} on {part}");
                }
                if many_steps {
                    name = format!("{name}, {} {}", if set.steady { "iteration" } else { "step" }, set.step);
                }
                match points(case, set, &ev, &defs, meshes, geometry, part, field, xy.x) {
                    Ok((x, y, note)) => {
                        notes.extend(note);
                        if x.is_empty() {
                            notes.push(format!("{name}: no values (the part lies outside the flow)"));
                        }
                        series.push(Series { name, x, y, unit: ev.unit(&field.name) });
                    }
                    Err(e) => notes.push(format!("{name}: {e}")),
                }
            }
        }
    }
    notes.dedup();
    let y_label = match xy.fields.as_slice() {
        [f] => f.label(),
        _ => String::new(),
    };
    Ok((Plot { title: m.name.clone(), x_label: xy.x.label().into(), y_label, series, style: m.style.clone() }, notes))
}

/// The points of a series (horizontal, vertical) and a note on how they were taken.
type Points = (Vec<f64>, Vec<f64>, Option<String>);

/// The values of `field` on `part` against `x`, in order along it, and a note when the axis
/// had to be another than asked for.
#[allow(clippy::too_many_arguments)]
fn points(
    case: &Case,
    set: &FieldSet,
    ev: &Evaluator,
    defs: &[fluidcraft_case::scene::DerivedPart],
    meshes: &[Geometry],
    geometry: &[Geometry],
    part: &str,
    field: &FieldRef,
    x: XyAxis,
) -> Result<Points, String> {
    let coordinate = |p: [f64; 3], axis: XyAxis| match axis {
        XyAxis::Y => p[1],
        XyAxis::Z => p[2],
        _ => p[0],
    };
    let mut note = None;
    let mut pts: Vec<(f64, f64)> = match defs.iter().find(|d| d.name == part).map(|d| &d.shape) {
        Some(PartShape::Line { from, to, points }) => {
            let n = if *points == 0 { fluidcraft_post::parts::LINE_POINTS } else { (*points).max(2) } as usize;
            let rows = fluidcraft_post::probe::along_line(set, ev, field, *from, *to, n)?;
            let len = fluidcraft_post::geom::norm(fluidcraft_post::geom::sub(*to, *from)).max(1e-300);
            rows.into_iter()
                .map(|(d, v)| {
                    let at: [f64; 3] = std::array::from_fn(|a| from[a] + d / len * (to[a] - from[a]));
                    (if x == XyAxis::Distance { d } else { coordinate(at, x) }, v)
                })
                .collect()
        }
        Some(PartShape::Point { at }) => {
            if x == XyAxis::Distance {
                note = Some(format!("\"{part}\" is a point: plotted at its X"));
            }
            vec![(coordinate(*at, x), fluidcraft_post::probe::value_at(set, ev, field, *at)?)]
        }
        Some(_) => {
            let (built, _) = part_values(set, ev, geometry, Parts { defs, meshes }, part, field)?;
            let Built::Surface(t, _) = built else { return Err(format!("\"{part}\" is not a surface")) };
            vertices(&t.prim.positions, &t.values, x, &coordinate)
        }
        // a boundary, by name or as <region>/<boundary>, or a mesh surface
        None => {
            let names = boundary_patches(case, part);
            let col: Vec<Option<Vec<f64>>> = set.zones.iter().enumerate().map(|(zi, z)| ev.scalar(zi, field).ok().filter(|v| v.len() == z.n_cells())).collect();
            if col.iter().all(Option::is_none) {
                return Err(format!("the solution has no field \"{}\"", field.label()));
            }
            let s = fluidcraft_post::surface::surfaces(set, &names, geometry, Some(&col), false);
            if s.surface.prim.positions.is_empty() {
                return Err(format!("no line probe, derived part, boundary or mesh surface is called \"{part}\""));
            }
            vertices(&s.surface.prim.positions, &s.surface.values, x, &coordinate)
        }
    };
    if x == XyAxis::Distance && !matches!(defs.iter().find(|d| d.name == part).map(|d| &d.shape), Some(PartShape::Line { .. } | PartShape::Point { .. })) {
        note = Some(format!("\"{part}\" is a surface: distance is along a line probe, so it is plotted against X"));
    }
    pts.retain(|(a, b)| a.is_finite() && b.is_finite());
    // in order along the axis
    pts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (x, y) = pts.into_iter().unzip();
    Ok((x, y, note))
}

/// The vertices of a surface (each place once) as points against the coordinate `x` picks.
fn vertices(positions: &[[f32; 3]], values: &[f64], x: XyAxis, coordinate: &dyn Fn([f64; 3], XyAxis) -> f64) -> Vec<(f64, f64)> {
    let mut seen = std::collections::HashSet::new();
    positions
        .iter()
        .zip(values)
        .filter(|(p, _)| seen.insert(p.map(f32::to_bits)))
        .map(|(p, v)| (coordinate(p.map(f64::from), x), *v))
        .collect()
}

/// The mesh patches of boundary `name` (by its name or as `<region>/<boundary>`): its own and
/// its surfaces'; any other name as it is (a mesh surface).
fn boundary_patches(case: &Case, name: &str) -> Vec<String> {
    let mut out = vec![];
    for r in case.setup.regions.iter() {
        for b in r.boundaries.iter().filter(|b| b.name == name || format!("{}/{}", r.name, b.name) == name) {
            out.push(b.name.clone());
            out.extend(b.surfaces.iter().cloned());
        }
    }
    if out.is_empty() {
        out.push(name.to_string());
    }
    out
}

/// What an XY plot can be taken on in `case`: its line probes, its derived surfaces and its
/// boundaries, each with what it is.
pub fn part_choices(case: &Case) -> Vec<(String, &'static str)> {
    let derived = case.derived_parts.iter().map(|d| (d.name.clone(), d.shape.label()));
    let boundaries = case.setup.regions.iter().flat_map(|r| r.boundaries.iter().map(|b| (b.name.clone(), "Boundary")));
    derived.chain(boundaries).collect()
}

/// A field as `plot.add` takes it: a name ("Pressure", the magnitude of a vector), or a name
/// with a component.
pub fn field_of(v: &serde_json::Value) -> Result<FieldRef, String> {
    match v {
        serde_json::Value::String(n) => Ok(FieldRef::new(n.clone())),
        v => serde_json::from_value(v.clone()).map_err(|e| format!("a field is a name (\"Pressure\") or {{\"name\": \"Velocity\", \"component\": \"x\"}}: {e}")),
    }
}
