// SPDX-License-Identifier: AGPL-3.0-or-later
//! The automated mesh as people see it: every size of the plan with why it is what it is, and
//! the quality of a generated mesh with a plain verdict on each check. `mesh.plan`,
//! `mesh.generate` and Studio's mesh panel all show these rows, so they read the same
//! everywhere.

use fluidcraft::case::{AutoMeshControls, Case, MeshKind, MeshLength, PolySource, SurfaceControl};
use fluidcraft_case::units::{shown_in, In};
use fluidcraft_case::{Resolved, Source};
pub use fluidcraft_fv::auto_mesh::{AutoMesh, MeshPlan, QualitySummary};
pub use fluidcraft_mesh::layers::LayerReport;
pub use fluidcraft_mesh::snap::SnapReport;
use serde::Serialize;
use serde_json::{json, Value};
use std::fmt;

/// One size of the plan.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PlanRow {
    /// Stable key, e.g. "base_size".
    pub field: &'static str,
    /// The name Studio shows, e.g. "Base size".
    pub label: &'static str,
    /// SI value (metres for sizes, a plain number for counts and ratios).
    pub value: f64,
    /// The value with its unit, e.g. "0.250 m".
    pub text: String,
    /// FluidCraft chose it (false: you set it).
    pub auto: bool,
    /// Why it is what it is.
    pub explain: String,
    /// The rule that chose it, or that you set it.
    pub source: Source,
    /// A size that may be given as a share of the base size: the value as a percent of it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub percent_of_base: Option<f64>,
    /// You gave it as a share of the base size, so it follows the base size.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub relative: bool,
    /// A setting that is a word, not a number: the word (`value` is then 1 or 0 for "on" and
    /// "off", the axis for a direction).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub word: Option<String>,
}

/// One check of a generated mesh.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct QualityRow {
    pub field: &'static str,
    pub label: &'static str,
    pub value: f64,
    pub text: String,
    /// Within what the solver handles well.
    pub ok: bool,
    /// What the solver handles well, in words ("below 70°"); empty for a number that is only
    /// information.
    pub limit: &'static str,
    /// What the number means and where the limit is.
    pub hint: &'static str,
}

/// A length for people: metres from 10 cm up, millimetres below that, micrometres below 0.1 mm; or in the unit
/// preferred for lengths.
pub fn length(v: f64) -> String {
    let a = v.abs();
    if shown_in("m") != "m" {
        In(v, "m").to_string()
    } else if a == 0.0 {
        "0 m".into()
    } else if a >= 100.0 {
        format!("{v:.0} m")
    } else if a >= 10.0 {
        format!("{v:.1} m")
    } else if a >= 0.1 {
        format!("{v:.3} m")
    } else if a >= 1e-4 {
        format!("{:.2} mm", v * 1e3)
    } else {
        format!("{:.1} µm", v * 1e6)
    }
}

/// A plain number without a cloud of digits: 1.2, 0.85, 1200.
fn number(v: f64) -> String {
    let s = format!("{v:.3}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

struct Shown(String);

impl fmt::Display for Shown {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// `r.explain(name)` with the value written as `text`.
fn explain_as<T>(r: &Resolved<T>, name: &str, text: &str) -> String {
    Resolved { value: Shown(text.to_string()), source: r.source.clone(), locked: r.locked }.explain(name)
}

fn row<T>(field: &'static str, label: &'static str, r: &Resolved<T>, value: f64, text: String) -> PlanRow {
    let explain = explain_as(r, &label.to_lowercase(), &text);
    PlanRow { field, label, value, text, auto: r.is_auto(), explain, source: r.source.clone(), percent_of_base: None, relative: false, word: None }
}

/// The wake refinement in words: "off", or "+X, 2 part lengths, spread 0°".
pub fn wake_text(p: &MeshPlan) -> String {
    let w = &p.wake;
    if !w.on.value {
        return "off".into();
    }
    format!("{}, {} part lengths, spread {}°", w.direction.value, number(w.length.value), number(w.spread_angle.value))
}

/// The rows of the wake refinement: on or off, its direction, length and spread angle.
fn wake_rows(p: &MeshPlan) -> Vec<PlanRow> {
    let w = &p.wake;
    let off = |mut r: PlanRow| {
        if !w.on.value {
            r.explain = format!("{} The wake refinement is off, so it is not used.", r.explain);
        }
        r
    };
    let on = if w.on.value { "on" } else { "off" };
    let mut onoff = row("wake", "Wake refinement", &w.on, if w.on.value { 1.0 } else { 0.0 }, if w.on.value { "On".into() } else { "Off".into() });
    onoff.word = Some(on.into());
    let d = w.direction.value;
    let mut dir = off(row("wake_direction", "Wake direction", &w.direction, d.axis() as f64, d.label().into()));
    dir.word = serde_json::to_value(d).ok().and_then(|v| v.as_str().map(String::from));
    let reach = w.length.value * p.body_length;
    let len = off(row("wake_length", "Wake length", &w.length, w.length.value, format!("{} part lengths ({})", number(w.length.value), length(reach))));
    let spread = off(row("wake_spread", "Spread angle", &w.spread_angle, w.spread_angle.value, format!("{}°", number(w.spread_angle.value))));
    vec![onoff, dir, len, spread]
}

/// What the meshers are good for, for the row's hover text.
const MESHER_HELP: &str = "Trimmed hexahedra are the fastest per cell. Polyhedra (mostly 14 faces) come from the same octree with about 2.3 times the cells, each with 14 neighbours instead of 6, and cost more per cell. Tetrahedra are the most robust round difficult shapes, about 12 to every cube of the octree. Advancing layers are for parts with sharp edges, as the advancing layer mesher of STAR-CCM+: the prism layers grow out from an even mesh of the surface, whole round every edge and into every corner, and polyhedra fill the rest. Prism layers stand on all of them (on tetrahedra and polyhedra they are extruded from the inflated surface, so they keep their whole thickness). The others stop at fewer cells than the trimmed mesh's 20 million: about 19 million tetrahedra, 3.5 million polyhedra.";

/// The choice of mesher: trimmed unless you picked another.
fn mesher_row(c: &AutoMeshControls) -> PlanRow {
    use fluidcraft::case::Mesher;
    let m = c.mesher;
    let r = if m.is_default() {
        Resolved::auto(m, "mesh.mesher", "trimmed hexahedral cells, the choice for most cases", vec![])
    } else {
        Resolved::user(m)
    };
    let mut row = row("mesher", "Mesher", &r, Mesher::ALL.iter().position(|x| *x == m).unwrap_or(0) as f64, m.label().to_string());
    row.word = Some(m.word().to_string());
    row.explain = format!("{} {MESHER_HELP}", row.explain);
    row
}

/// Keep the setting in value.list even if a different mesher is selected.
fn adaptive_quality_row(c: &AutoMeshControls) -> PlanRow {
    let on = c.adaptive_quality;
    let setting = if on {
        Resolved::user(true)
    } else {
        Resolved::auto(false, "mesh.adaptive_quality", "off by default", vec![])
    };
    let mut r = row("adaptive_quality", "Adaptive mesh quality", &setting, if on { 1.0 } else { 0.0 }, if on { "On" } else { "Off" }.into());
    r.word = Some(if on { "on" } else { "off" }.into());
    r.explain.push_str(
        " Experimental option for trimmed hexahedra. Checks surface snapping and prism layers and tries again where they fail. It can add cells and take longer to generate.",
    );
    r
}

/// The plan's sizes in the order the mesher uses them.
pub fn plan_rows(p: &MeshPlan) -> Vec<PlanRow> {
    let b = p.base_size.value;
    let len = |field, label, r: &Resolved<f64>| row(field, label, r, r.value, length(r.value));
    let ratio = |field, label, r: &Resolved<f64>| row(field, label, r, r.value, number(r.value));
    // a size that may be a share of the base size says which share; given as one, it says so
    let share = |field, label: &'static str, r: &Resolved<f64>, set: Option<MeshLength>| {
        let mut row = len(field, label, r);
        row.percent_of_base = (b > 0.0).then(|| 100.0 * r.value / b);
        if let Some(MeshLength::PercentOfBase(pc)) = set {
            row.relative = true;
            row.explain = format!("{} = {} is {} % of the base size ({}), set by you; reset it to let FluidCraft choose.", label.to_lowercase(), row.text, number(pc), length(b));
        }
        row
    };
    let c = &p.controls;
    // the fluid inside the parts has no wake, and one mesher so far
    let around = p.inside.is_none();
    let (mut mesher, mut adaptive) = (mesher_row(c), adaptive_quality_row(c));
    if !around {
        mesher.explain = "The inside of the parts is meshed with trimmed hexahedra only so far.".into();
        adaptive.explain = "Extra wall refinement and quality checks for the flow around the parts: the mesh inside them has none.".into();
    }
    let mut wake_size = share("wake_size", "Wake cell size", &p.wake_size, c.wake_size);
    if !p.wake.on.value {
        wake_size.explain = format!("{} The wake refinement is off, so it is not used.", wake_size.explain);
    }
    // curvature and gap refinement: the number is 0 while off
    let local = |field, label, r: &Resolved<Option<f64>>, unit: &str| {
        let on = r.value;
        let text = on.map_or("off".to_string(), |v| format!("{} {unit}", number(v)));
        row(field, label, r, on.unwrap_or(0.0), text)
    };
    let mut rows = vec![
        mesher,
        adaptive,
        len("base_size", "Base size", &p.base_size),
        share("surface_size", "Surface cell size", &p.surface_size, c.surface_size),
        local("curvature", "Curvature refinement", &p.curvature, "points per circle"),
        local("proximity", "Gap refinement", &p.proximity, "cells per gap"),
        share("min_surface_size", "Minimum surface size", &p.min_surface_size, c.min_surface_size),
    ];
    if around {
        rows.extend(wake_rows(p));
        rows.push(wake_size);
    }
    rows.extend([
        ratio("growth", "Growth rate", &p.growth),
        row("prism_layers", "Prism layers", &p.prism_layers, p.prism_layers.value as f64, p.prism_layers.value.to_string()),
        ratio("y_plus", "Target y+", &p.y_plus),
        len("first_layer", "First layer thickness", &p.first_layer),
        ratio("prism_ratio", "Prism layer ratio", &p.prism_ratio),
        share("total_thickness", "Prism layer total thickness", &p.total_thickness, c.total_thickness),
    ]);
    rows
}

/// Each quality check with a verdict: every check of [`check_rows`] when the summary has the
/// whole check, else the five a mesh kept by an older version has.
pub fn quality_rows(q: &QualitySummary) -> Vec<QualityRow> {
    if let Some(d) = &q.detail {
        return check_rows(d);
    }
    vec![cells_row(q.cells), non_orthogonality_row(q.max_non_orthogonality), skewness_row(q.max_skewness), min_volume_row(q.min_volume), bad_cells_row(q.bad_cells)]
}

fn count(n: usize) -> String {
    if n >= 100_000 {
        format!("{:.2} M", n as f64 / 1e6)
    } else {
        n.to_string()
    }
}

fn cells_row(n: usize) -> QualityRow {
    QualityRow { field: "cells", label: "Cells", value: n as f64, text: count(n), ok: n > 0, limit: "above 0", hint: "cells in the mesh; time and memory grow with it" }
}

fn non_orthogonality_row(v: f64) -> QualityRow {
    QualityRow {
        field: "max_non_orthogonality",
        label: "Max non-orthogonality",
        value: v,
        text: format!("{v:.1}°"),
        ok: v < 70.0,
        limit: "below 70°",
        hint: "angle between the line joining two cell centres and their shared face's normal: below 70° is good; 70 to 85° is common on the top prism layer over a snapped wall, where the solver's non-orthogonal correction copes but converges more slowly, and a smoother hand-over from the last layer lowers it; above 85° the solution may not converge",
    }
}

fn skewness_row(v: f64) -> QualityRow {
    QualityRow {
        field: "max_skewness",
        label: "Max skewness",
        value: v,
        text: number(v),
        ok: v <= 0.5,
        limit: "at most 0.5",
        hint: "how far a face's centre lies from the line joining the two cell centres, as a fraction of that line; values to the face get less accurate above 0.5. Thin prism layers raise it, where it matters less because the flow changes little along the wall",
    }
}

fn min_volume_row(v: f64) -> QualityRow {
    QualityRow {
        field: "min_volume",
        label: "Smallest cell volume",
        value: v,
        text: format!("{v:.3e} m³"),
        ok: v > 0.0,
        limit: "above 0 m³",
        hint: "a cell with no volume or a negative one is broken and stops the solver",
    }
}

/// The smallest cell of a mesh away from its walls, `h` m across: the one that limits the time step of most runs in time.
pub fn free_cell_row(h: f64) -> QualityRow {
    QualityRow {
        field: "free_cell_size",
        label: "Smallest cell away from walls",
        value: h,
        text: length(h),
        ok: true,
        limit: "",
        hint: "the edge of the smallest cell that is farther from the walls than it is long: the flow crosses it, so its size and the speed of the flow set the time step of a run in time. The thinner cells along a wall do not count, since the flow goes along them",
    }
}

fn bad_cells_row(n: usize) -> QualityRow {
    QualityRow {
        field: "bad_cells",
        label: "Bad cells",
        value: n as f64,
        text: n.to_string(),
        ok: n == 0,
        limit: "none",
        hint: "cells with a face above 70° non-orthogonality or with no volume; on prism layers over a snapped wall the top layer often has such faces, which the solver handles more slowly, while a cell with no volume stops it",
    }
}

/// The checks of any mesh, each with a verdict and the limit it is judged by (`mesh.check`, and
/// the quality a generated mesh keeps): its size, its extents along X, Y and Z, the cell volumes,
/// non-orthogonality, skewness, volume change (STAR-CCM+'s "Volume Change") and aspect ratio
/// (Fluent's "Maximum Aspect Ratio").
pub fn check_rows(q: &fluidcraft_mesh::quality::Quality) -> Vec<QualityRow> {
    let (lo, hi) = q.bounds;
    let extent = |a: usize, field: &'static str, label: &'static str| {
        let e = (hi[a] - lo[a]).max(0.0);
        QualityRow {
            field,
            label,
            value: e,
            text: format!("{} ({} to {})", length(e), length(lo[a]), length(hi[a])),
            ok: e.is_finite() && e > 0.0,
            limit: "",
            hint: "the size of the mesh along this axis, from its smallest to its largest coordinate (Fluent: Domain Extents); compare it with the part and the tunnel to check that the mesh is in the unit you think",
        }
    };
    let ar = q.max_aspect_ratio;
    vec![
        cells_row(q.n_cells),
        QualityRow { field: "faces", label: "Faces", value: q.n_faces as f64, text: count(q.n_faces), ok: true, limit: "", hint: "faces between cells and on the boundary" },
        QualityRow { field: "points", label: "Points", value: q.n_points as f64, text: count(q.n_points), ok: true, limit: "", hint: "corner points of the cells" },
        extent(0, "extent_x", "Domain extent X"),
        extent(1, "extent_y", "Domain extent Y"),
        extent(2, "extent_z", "Domain extent Z"),
        min_volume_row(q.min_volume),
        QualityRow { field: "max_volume", label: "Largest cell volume", value: q.max_volume, text: format!("{:.3e} m³", q.max_volume), ok: true, limit: "", hint: "the largest cell, usually far from the part" },
        QualityRow {
            field: "negative_volumes",
            label: "Cells with no volume",
            value: q.n_negative_volumes as f64,
            text: q.n_negative_volumes.to_string(),
            ok: q.n_negative_volumes == 0,
            limit: "none",
            hint: "cells whose volume is zero or negative (turned inside out): the solver cannot run on them; remake the mesh, or repair it in the program that made it",
        },
        non_orthogonality_row(q.max_non_orthogonality),
        QualityRow {
            field: "mean_non_orthogonality",
            label: "Mean non-orthogonality",
            value: q.mean_non_orthogonality,
            text: format!("{:.1}°", q.mean_non_orthogonality),
            ok: true,
            limit: "",
            hint: "the non-orthogonality averaged over the faces between cells; a few degrees on a good mesh",
        },
        QualityRow {
            field: "non_orthogonal_faces",
            label: "Faces above 70°",
            value: q.n_severely_non_orthogonal as f64,
            text: count(q.n_severely_non_orthogonal),
            ok: q.n_severely_non_orthogonal == 0,
            limit: "none",
            hint: "faces between cells whose non-orthogonality is above 70°: how widespread the worst cells are",
        },
        bad_cells_row(q.n_bad_cells),
        skewness_row(q.max_skewness),
        QualityRow {
            field: "min_volume_change",
            label: "Min volume change",
            value: q.min_volume_change,
            text: if q.min_volume_change > 0.0 && q.min_volume_change < 0.001 { format!("{:.1e}", q.min_volume_change) } else { number(q.min_volume_change) },
            ok: q.min_volume_change > 0.01,
            limit: "above 0.01",
            hint: "a cell's volume over that of its largest neighbour (1 when no neighbour is larger; STAR-CCM+: Volume Change): below 0.01 a cell is a hundred times smaller than the cell beside it, which the solver handles poorly",
        },
        QualityRow {
            field: "max_aspect_ratio",
            label: "Max aspect ratio",
            value: ar.min(1e12),
            text: if ar.is_finite() { if ar >= 1000.0 { format!("{ar:.0}") } else { number(ar) } } else { "a flat cell".to_string() },
            ok: ar <= 10_000.0,
            limit: "at most 10000",
            hint: "the longest over the shortest distance from a cell's centre to its faces and corners (Fluent: Maximum Aspect Ratio; a cube has 1.73): thin prism layer cells at a wall reach hundreds to thousands, which the solver handles; far above that, or large values away from the walls, slow convergence",
        },
    ]
}

/// How well the stepped wall reached the part's surface.
pub fn snap_rows(s: &SnapReport) -> Vec<QualityRow> {
    vec![
        QualityRow {
            field: "snapped",
            label: "Wall points on the surface",
            value: s.snapped as f64,
            text: s.snapped.to_string(),
            ok: true,
            limit: "",
            hint: "points of the stepped octree wall moved onto the part's surface",
        },
        QualityRow {
            field: "max_gap",
            label: "Largest gap to the surface",
            value: s.max_gap,
            text: format!("{} ({:.0}% of a wall cell; {} points held back)", length(s.max_gap), 100.0 * s.max_gap_ratio, s.held_back),
            ok: s.max_gap_ratio <= 0.25,
            limit: "at most a quarter of a wall cell",
            hint: "where a point could not reach the surface without spoiling a cell, the wall stays stepped; above a quarter of a wall cell a finer surface cell size helps",
        },
    ]
}

/// How the prism layers came out; no rows when the mesh has none.
pub fn layer_rows(l: &LayerReport) -> Vec<QualityRow> {
    if l.layers == 0 {
        return vec![];
    }
    let v = l.handoff.map_or(l.min_last_to_cell, |h| h.min_ratio);
    // every layered wall face carries `layers` prism cells
    let layered = l.prism_cells / l.layers.max(1);
    vec![
        QualityRow {
            field: "prism_cells",
            label: "Prism layer cells",
            value: l.prism_cells as f64,
            text: format!("{} in {} layers", l.prism_cells, l.layers),
            ok: l.prism_cells > 0,
            limit: "above 0",
            hint: "cells of the prism layers on the walls; they resolve the boundary layer",
        },
        QualityRow {
            field: "layer_thickness",
            label: "Prism layer thickness",
            value: l.thickness,
            text: if l.thin_faces > 0 {
                format!("{}, under half of it on {} of {} wall faces", length(l.thickness), l.thin_faces, layered)
            } else if l.thin_widths.is_empty() {
                format!("{}, on no wall face under half of it", length(l.thickness))
            } else {
                format!("{}, and its share of the cell where the wall cells are finer", length(l.thickness))
            },
            ok: l.thin_faces * 10 <= layered,
            limit: "at least half the planned thickness on nine in ten wall faces",
            hint: "the planned stack; where snapping left a wall cell thin, or the full stack's prisms would not stand on the wall's shape, the stack is thinned there, and under half its thickness it covers less of the boundary layer than planned",
        },
        QualityRow {
            field: "last_layer",
            label: "Last layer to the cell above",
            value: v,
            text: match l.handoff {
                Some(h) => format!("{} of the cell above (measured), {} of {} below 0.2, worst at wall face {}", number(v), h.below_target, h.columns, h.worst_wall),
                None => format!("{} of the cell above (builder estimate)", number(v)),
            },
            ok: v >= 0.2,
            limit: "at least 0.2",
            hint: "Minimum last prism thickness divided by the adjacent core height. Complete trimmed stacks use twice the normal distance from the cap to the core cell centre. Most trimmed meshes are below 0.2: a larger prism ratio (up to 1.5) makes the step smaller, smaller cells do not.",
        },
    ]
}

/// The case with its solver on the automated mesh `mesh` (the solver's own mesh when `None`),
/// as [`crate::fv::automated_mesh`] wants it. Fails with a reason a person can act on when
/// the mesh is not an automated one, or when its region meshes from a sea plan instead.
pub fn automated_case(case: &Case, mesh: Option<&str>) -> Result<Case, String> {
    let name = mesh.unwrap_or(&case.solver.mesh);
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    if !matches!(m.kind, MeshKind::Polyhedral { source: PolySource::Automated { .. } }) {
        return Err(format!("mesh \"{name}\" is a {}: only an automated mesh has a plan", m.kind.describe()));
    }
    let mut c = case.clone();
    c.sync_setup();
    if c.meshes_from_sea_plan() {
        return Err("this case's automated mesh is made from its region's sea mesh plan (value.list lists its sizes)".into());
    }
    c.solver.mesh = name.to_string();
    // the automated mesh's flow comes in at the tunnel's inlet, also while another mesh is used
    c.inlets_follow_the_mesh();
    Ok(c)
}

/// The plan as JSON, for `mesh.plan`.
pub fn plan_json(name: &str, p: &MeshPlan) -> Value {
    let mut v = json!({
        "mesh": name,
        "sizes": plan_rows(p),
        "body_length": p.body_length,
        "thin_for_its_length": p.thin.map(|t| json!({"mean_thickness": t.thickness, "surface_cells_across": t.thickness / p.size_on_the_parts(), "surface_size_it_needs": t.needs})),
        "domain": {"min": p.min, "max": p.max},
        "wake_box": p.wake_box().map(|(lo, hi)| json!({"min": lo, "max": hi})),
        "wake": {"on": p.wake.on.value, "direction": p.wake.direction.value, "length": p.wake.length.value, "spread_angle": p.wake.spread_angle.value, "boxes": p.wake_boxes().into_iter().map(|(lo, hi)| json!({"min": lo, "max": hi})).collect::<Vec<_>>()},
        "flow": {"speed": p.flow.speed, "nu": p.flow.nu, "y_plus": p.flow.y_plus},
        "zones": zones_json(p),
        "physics_zones": physics_zones_json(p),
        "surfaces": surfaces_json(p),
        "surface_controls": surface_controls_json(p),
        "warnings": p.warnings(),
        "planned_cells": crate::mesh::estimate_cells(p),
        "cell_limit": fluidcraft_fv::auto_mesh::cell_limit(p.controls.mesher),
        "cell_limit_text": crate::mesh::cell_limit_text(Some(crate::mesh::estimate_cells(p)), fluidcraft_fv::auto_mesh::cell_limit(p.controls.mesher)),
        "change": format!("set any size with value.set on node \"meshes/{name}\" and the field of its row (\"0.4 m\", or \"5 %\" of the base size for the surface and wake cell sizes and the total thickness; prism_layers 0 makes none; adaptive_quality true enables extra wall refinement and quality checks for trimmed cells; wake \"off\" or \"on\", wake_direction \"+x\" … \"-z\", wake_length in part lengths, wake_spread in degrees), and hand it back with value.reset: what you leave automatic follows what you set. Give some surfaces a cell size of their own or no prism layers with mesh.control.add. Add refinement zones (a sphere, box or cylinder with a cell size, in metres) for finer cells where the flow needs them with mesh.zone.add, and change or delete them with mesh.zone.set and mesh.zone.delete. A physics zone refines its own shape by its model (physics_zones); its refine, set with zone.set, is \"auto\", \"off\" or {{\"size\": m}}"),
    });
    // the fluid inside the parts: its width instead of a body's length, no wake, and one mesher
    if let (Some(w), Some(o)) = (&p.inside, v.as_object_mut()) {
        for k in ["body_length", "wake_box", "wake"] {
            o.remove(k);
        }
        let kinds = |b: fluidcraft_fv::auto_mesh::inside::Bound| p.named().into_iter().filter(|(i, _)| w.bounds[*i] == b).map(|(_, n)| n).collect::<Vec<_>>();
        use fluidcraft_fv::auto_mesh::inside::Bound;
        o.insert("hydraulic_diameter".into(), json!(p.body_length));
        o.insert("inside".into(), json!({"volume_m3": w.volume, "walls": kinds(Bound::Wall), "slip_planes": kinds(Bound::Slip), "openings": kinds(Bound::Opening), "narrowest_opening_m": w.widths.iter().copied().filter(|d| *d > 0.0).reduce(f64::min)}));
        o.insert("change".into(), json!(format!("the mesh fills the fluid inside the parts (region.set domain.fluid). Set any size with value.set on node \"meshes/{name}\" and the field of its row (\"4 mm\", or \"50 %\" of the base size for the surface cell size and the total thickness; prism_layers 0 makes none; proximity is the cells across a narrow passage), and hand it back with value.reset: what you leave automatic follows what you set. Give some surfaces a cell size of their own or no prism layers with mesh.control.add, and finer cells in a sphere, box or cylinder with mesh.zone.add")));
    }
    v
}

/// What each part surface gets, by the name the solver binds it by: its cell size, whether it
/// has the prism layers, and the surface controls that make it so.
pub fn surfaces_json(p: &MeshPlan) -> Value {
    let layered = p.prism_layers.value > 0;
    let rows: Vec<Value> = p
        .named()
        .into_iter()
        .map(|(i, n)| {
            let (size, layers, controls) = p.surfaces.get(i).map_or((p.surface_size.value, true, vec![]), |s| (s.size, s.layers, s.controls.clone()));
            json!({"surface": n, "cell_size": size, "cell_size_text": length(size), "prism_layers": layered && layers, "controls": controls})
        })
        .collect();
    json!(rows)
}

/// The surface controls of the plan, each with what it gives the surfaces it covers.
pub fn surface_controls_json(p: &MeshPlan) -> Value {
    json!(p.controls.surfaces.iter().map(|c| control_json(c, Some(p))).collect::<Vec<_>>())
}

/// One surface control as you made it, and with a plan the part surfaces it covers and the cell
/// size it makes.
pub fn control_json(c: &SurfaceControl, p: Option<&MeshPlan>) -> Value {
    let mut v = json!({"name": c.name, "surfaces": c.surfaces, "size": c.size, "prism_layers": c.prism_layers});
    if let Some(p) = p {
        let covers: Vec<&str> = p.named().into_iter().map(|(_, n)| n).filter(|n| c.covers(n)).collect();
        v["covers"] = json!(covers);
        v["cell_size_text"] = json!(match c.size {
            Some(s) => length(s.metres(p.base_size.value)),
            None => format!("the mesh's surface cell size ({})", length(p.surface_size.value)),
        });
        if let Some(s) = c.size {
            v["cell_size"] = json!(s.metres(p.base_size.value));
        }
    }
    v
}

/// The settings of automated mesh `name`, to change its surface controls; or why it has none:
/// it is another kind of mesh, or a lifeboat drop's, which its region's sea mesh plan sizes.
pub fn controls_mut<'a>(case: &'a mut Case, name: &str) -> Result<&'a mut AutoMeshControls, String> {
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    if !matches!(m.kind, MeshKind::Polyhedral { source: PolySource::Automated { .. } }) {
        return Err(format!("mesh \"{name}\" is a {}: only an automated mesh has surface controls", m.kind.describe()));
    }
    automated_case(case, Some(name))?;
    match case.meshes.find(name).and_then(|i| case.meshes.get_mut(i)).map(|m| &mut m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } }) => Ok(controls),
        _ => Err(format!("there is no mesh \"{name}\"")),
    }
}

/// What the `mesh.control.*` commands answer: the surface control `name` as it is now (none
/// after a delete), all of the mesh's surface controls, the part surfaces they can cover and what
/// to know about them. Before the mesh can be planned (no part yet), the controls as you made them.
pub fn control_result(case: &Case, mesh: &str, name: Option<&str>) -> Value {
    let node = match name {
        Some(n) => format!("meshes/{mesh}/controls/{n}"),
        None => format!("meshes/{mesh}"),
    };
    let mut r = json!({"mesh": mesh, "node": node});
    match automated_case(case, Some(mesh)).and_then(|c| crate::fv::automated_plan(&c)) {
        Ok(p) => {
            r["surface_controls"] = surface_controls_json(&p);
            r["surfaces"] = json!(p.named().into_iter().map(|(_, n)| n).collect::<Vec<_>>());
            r["warnings"] = json!(p.warnings().into_iter().filter(|w| w.starts_with("surface control")).collect::<Vec<_>>());
        }
        Err(e) => {
            let controls = match case.meshes.by_name(mesh).map(|m| &m.kind) {
                Some(MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } }) => controls.surfaces.iter().map(|c| control_json(c, None)).collect(),
                _ => vec![],
            };
            r["surface_controls"] = json!(controls);
            r["note"] = json!(format!("the part surfaces a control covers show once the mesh can be planned: {e}"));
        }
    }
    if let Some(n) = name {
        r["control"] = r["surface_controls"].as_array().and_then(|l| l.iter().find(|c| c["name"] == n)).cloned().unwrap_or(Value::Null);
    }
    r
}

/// The plan's refinement zones with the cell size each makes, for `mesh.plan`.
pub fn zones_json(p: &MeshPlan) -> Value {
    let zones: Vec<Value> = p
        .zones
        .iter()
        .map(|z| {
            let h = z.cell_size(p.base_size.value);
            json!({"name": z.name, "shape": z.shape, "size": z.size, "cell_size": h, "cell_size_text": length(h), "cells_about": (z.volume() / h.powi(3)).round()})
        })
        .collect();
    json!(zones)
}

/// The refinements the physics zones ask for ("Refine the mesh here" on each zone), for
/// `mesh.plan`: each with the cell size it makes and about how many cells, and whether
/// FluidCraft chose the size by the zone's model (and why) or the zone has one of its own.
pub fn physics_zones_json(p: &MeshPlan) -> Value {
    let rows: Vec<Value> = p
        .physics_zones
        .iter()
        .map(|l| {
            let h = l.zone.cell_size(p.base_size.value);
            let why = match &l.size.source {
                fluidcraft_case::Source::Auto { formula, .. } => formula.clone(),
                fluidcraft_case::Source::User => "the cell size set on the physics zone".into(),
            };
            json!({
                "physics_zone": l.zone.name, "model": l.model, "shape": l.zone.shape, "size": l.size.value, "auto": l.size.is_auto(), "why": why,
                "cell_size": h, "cell_size_text": length(h), "cells_about": (l.zone.volume() / h.powi(3)).round(), "text": format!("from physics zone {}", l.zone.name),
            })
        })
        .collect();
    json!(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn last_layer_prefers_the_measured_core_spacing() {
        let mut r = LayerReport { layers: 1, prism_cells: 2, min_last_to_cell: 0.3, ..Default::default() };
        let last = |r: &LayerReport| layer_rows(r).into_iter().find(|c| c.field == "last_layer").unwrap();
        assert!(last(&r).ok && last(&r).text.contains("estimate"));
        r.handoff = Some(fluidcraft_mesh::layers::Handoff { columns: 2, below_target: 1, min_ratio: 0.15, worst_wall: 27, last_height: 0.015, core_height: 0.1 });
        let row = last(&r);
        assert!(!row.ok && row.value == 0.15 && row.text.contains("1 of 2") && row.text.contains("27"));
    }

    #[test]
    fn lengths_read_well() {
        assert_eq!(length(120.0), "120 m");
        assert_eq!(length(12.34), "12.3 m");
        assert_eq!(length(0.0), "0 m");
        assert_eq!(length(0.25), "0.250 m");
        assert_eq!(length(0.0123), "12.30 mm");
        assert_eq!(length(1.5e-5), "15.0 µm");
        assert_eq!(number(1.2000000000000002), "1.2");
        assert_eq!(number(3.0), "3");
    }

    #[test]
    fn explanations_use_the_shown_value() {
        let r = Resolved::auto(0.30000000000000004, "automesh.base", "a fifth of the body length", vec![]);
        let row = row("base_size", "Base size", &r, r.value, length(r.value));
        assert_eq!(row.explain, "base size = 0.300 m is automatic: a fifth of the body length.");
        assert!(row.auto);
        let q = QualitySummary { cells: 1200, max_non_orthogonality: 72.0, max_skewness: 0.2, min_volume: 1e-6, bad_cells: 3, detail: None };
        let bad: Vec<&str> = quality_rows(&q).iter().filter(|r| !r.ok).map(|r| r.field).collect();
        assert_eq!(bad, ["max_non_orthogonality", "bad_cells"]);
    }
}
