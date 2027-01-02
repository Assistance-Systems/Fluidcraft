// SPDX-License-Identifier: AGPL-3.0-or-later
//! Check any mesh (`mesh.check`, Studio's right-click **Check mesh**): an imported file, a block,
//! an automated or a sea mesh is made or read the way a run gets it ([`crate::mesh::obtain`]) and
//! every number of [`fluidcraft_mesh::quality`] comes back as a row with its verdict and the limit
//! it is judged by (STAR-CCM+'s Mesh Diagnostics, Fluent's Mesh > Check and Report Quality):
//! cells, faces and points, the extents along X, Y and Z, the cell volumes, non-orthogonality,
//! skewness, volume change and aspect ratio, and the mesh's surfaces with their face counts. The
//! worst cells of each quality number come with their centre's X, Y and Z, to find them (Fluent's
//! Report Poor Quality Elements). A lattice is laid out by its solver at each run: its check gives
//! its grids, cell size and memory.

use crate::automesh::{check_rows, length, QualityRow};
use crate::mesh::{PartBox, Source};
use fluidcraft::case::{Case, MeshCheck, MeshKind, SolverMethod};
use fluidcraft_case::units::In;
use fluidcraft_mesh::quality::{self, Metric};
use fluidcraft_mesh::PolyMesh;
use serde_json::{json, Value};
use std::path::Path;

/// The extents of a box as JSON: corners, sizes and a line to read.
pub fn extents_json(lo: [f64; 3], hi: [f64; 3]) -> Value {
    let size = [0, 1, 2].map(|a| (hi[a] - lo[a]).max(0.0));
    json!({"min": lo, "max": hi, "size": size, "text": extents_text(size)})
}

/// "X 36.0 m, Y 17.8 m, Z 17.4 m".
pub fn extents_text(size: [f64; 3]) -> String {
    format!("X {}, Y {}, Z {}", length(size[0]), length(size[1]), length(size[2]))
}

/// A failing check in words: "max non-orthogonality 78.1° (good: below 70°)"; a check kept
/// before checks named their limit gets today's.
pub fn to_look_at(c: &MeshCheck) -> String {
    if c.limit.is_empty() {
        MeshCheck { limit: crate::mesh::check_limit(&c.field).into(), ..c.clone() }.to_look_at()
    } else {
        c.to_look_at()
    }
}

/// The check's one line for the Output: size, extents and what to look at. `fit`: nothing that fails hinders a run.
fn summary(name: &str, cells: usize, size: [f64; 3], checks: &[MeshCheck], fit: bool) -> String {
    let bad: Vec<String> = checks.iter().filter(|c| !c.ok).map(to_look_at).collect();
    let verdict = match bad.len() {
        0 => "every check is within what the solver handles well".to_string(),
        _ if fit => MeshCheck::fit_to_run(&bad),
        1 => format!("1 check to look at: {}", bad[0]),
        n => format!("{n} checks to look at: {}", bad.join("; ")),
    };
    format!("mesh \"{name}\": {} cells, extents {}; {verdict}", count(cells), extents_text(size))
}

/// The `n` worst cells of each quality number ([`Metric::ALL`]), worst first, each with its centre
/// (m) and value, and how many cells fail the number's limit.
pub fn worst_cells(m: &PolyMesh, n: usize) -> Vec<Value> {
    let centres = m.cell_centres();
    Metric::ALL
        .into_iter()
        .map(|metric| {
            let values = quality::cell_values(m, metric);
            let failing = values.iter().filter(|&&v| metric.fails(v)).count();
            let cells: Vec<Value> = quality::worst(&values, metric, n)
                .into_iter()
                .map(|c| {
                    let (x, v) = (centres[c], values[c]);
                    json!({"cell": c, "x": x[0], "y": x[1], "z": x[2], "value": v, "text": metric.text(v), "fails": metric.fails(v)})
                })
                .collect();
            json!({"quality": metric.name(), "key": metric.key(), "unit": metric.unit(), "bad_when": metric.bad_when(), "failing": failing, "cells": cells})
        })
        .collect()
}

/// Where the worst cell of each failing quality number is, a line each: "Non-orthogonality: 12
/// cells above 70°, the worst 78.1° at X 1.234 m, Y 0.500 m, Z 0.200 m".
pub fn worst_lines(worst: &[Value]) -> Vec<String> {
    worst
        .iter()
        .filter(|w| w["failing"].as_u64().unwrap_or(0) > 0)
        .filter_map(|w| {
            let c = w["cells"].get(0)?;
            let n = w["failing"].as_u64().unwrap_or(0);
            let at = |k: &str| c[k].as_f64().map_or("?".into(), |v| format!("{v:.4}", v = In(v, "m")));
            Some(format!(
                "{}: {} cell{} {}, the worst {} at X {}, Y {}, Z {}",
                w["quality"].as_str().unwrap_or(""),
                count(n as usize),
                if n == 1 { "" } else { "s" },
                w["bad_when"].as_str().unwrap_or(""),
                c["text"].as_str().unwrap_or(""),
                at("x"),
                at("y"),
                at("z")
            ))
        })
        .collect()
}

/// Check mesh `name` of the case: made or read as a run gets it (the generated mesh when it is up
/// to date, else read or made now, not kept), every check with its verdict and limit, and the
/// `worst` worst cells of each quality number. `part_box` (m) saves reading the part.
pub fn check(case: &Case, case_file: Option<&Path>, name: &str, part_box: Option<PartBox>, worst: usize) -> Result<Value, String> {
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    if let MeshKind::Lattice { cells } = m.kind {
        return lattice(case, name, cells, part_box.or_else(|| crate::mesh::part_box_of(case)));
    }
    let (made, _, source) = crate::mesh::obtain(case, case_file, false, name, part_box)?;
    let q = match &made.quality.detail {
        Some(d) => d.clone(),
        None => fluidcraft_mesh::quality::check(&made.mesh),
    };
    let rows = check_rows(&q);
    // the wall and the prism layers of an automated mesh, as it was made
    let extra: Vec<MeshCheck> = made.checks.iter().filter(|c| rows.iter().all(|r| r.field != c.field)).cloned().collect();
    let mut checks: Vec<MeshCheck> = rows.into_iter().map(crate::mesh::check).collect();
    checks.extend(extra);
    let generated = m.generated.as_ref().is_some_and(|g| g.inputs_hash == made.hash);
    let what = match (generated, source) {
        (true, _) => "the generated mesh kept with the case",
        (false, Source::Made) => "made now as a run would make it (not kept: Generate mesh, mesh.make, keeps it)",
        (false, _) => "the mesh a run would use, from memory (not kept with the case: Generate mesh, mesh.make, keeps it)",
    };
    let patches: Vec<Value> = made.mesh.patches().iter().map(|p| json!({"name": p.name, "type": p.kind.foam_name(), "faces": p.len})).collect();
    let (lo, hi) = q.bounds;
    let worst = if worst > 0 { worst_cells(&made.mesh, worst) } else { vec![] };
    let fit = MeshCheck::before_a_run(&checks, m.kind.is_automated()).is_empty();
    Ok(json!({
        "mesh": name,
        "type": m.kind.describe(),
        "checked": what,
        "generated": generated,
        "cells": q.n_cells,
        "faces": q.n_faces,
        "points": q.n_points,
        "extents": extents_json(lo, hi),
        "checks": crate::mesh::checks_json(&checks),
        "ok": checks.iter().all(|c| c.ok),
        "fit_to_run": fit,
        "to_look_at": checks.iter().filter(|c| !c.ok).map(to_look_at).collect::<Vec<_>>(),
        "patches": patches,
        "warnings": made.warnings,
        "worst_lines": worst_lines(&worst),
        "worst_cells": worst,
        "summary": summary(name, q.n_cells, q.extents(), &checks, fit),
    }))
}

/// A lattice's check: its grids (coarsest first), the finest cell size, the cells of all levels,
/// the memory the solver needs and the tunnel's extents.
fn lattice(case: &Case, name: &str, cells: usize, part_box: Option<PartBox>) -> Result<Value, String> {
    let (lo, hi) = part_box.ok_or("a lattice is laid out around the part: import the part first")?;
    let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
    let mut o = case.tunnel_opts();
    o.cells = cells;
    let grids = fluidcraft::tunnel::level_grids(size, &o)?;
    let coarse = grids.first().ok_or("the lattice has no grid")?;
    let fine = grids.last().unwrap_or(coarse);
    let (n, _) = fluidcraft::tunnel::level_cells(&grids);
    let collision = match case.solver.method {
        SolverMethod::Lbm { collision, .. } => collision,
        _ => case.tunnel.collision,
    };
    let bytes = (n as u64).saturating_mul(fluidcraft::tunnel::bytes_per_cell(collision, o.precision) as u64);
    // the coarsest grid spans the tunnel; its cell centres start half a cell in
    let from = [0, 1, 2].map(|a| lo[a] + coarse.origin[a] - 0.5 * coarse.dx);
    let to = [0, 1, 2].map(|a| from[a] + coarse.dims()[a] as f64 * coarse.dx);
    let grid = |g: &fluidcraft::geometry::Grid| format!("{} × {} × {}", g.nx, g.ny, g.nz);
    let rows = vec![
        QualityRow { field: "cells", label: "Cells", value: n as f64, text: count(n), ok: n > 0, limit: "above 0", hint: "cells of every level together; time and memory grow with them" },
        QualityRow { field: "grid", label: "Grid", value: coarse.n() as f64, text: grid(coarse), ok: true, limit: "", hint: "the cells along X, Y and Z of the coarsest level, which fills the tunnel" },
        QualityRow { field: "levels", label: "Refinement levels", value: grids.len() as f64, text: grids.len().to_string(), ok: true, limit: "", hint: "nested boxes around the part and its wake, each with half the cell size of the one outside it" },
        QualityRow { field: "cell_size", label: "Cell size", value: fine.dx, text: length(fine.dx), ok: fine.dx > 0.0, limit: "", hint: "the cell size of the finest level, at the part" },
        QualityRow {
            field: "memory",
            label: "Memory",
            value: bytes as f64,
            text: format!("{:.2} GB", bytes as f64 / 1e9),
            ok: true,
            limit: "",
            hint: "what the lattice Boltzmann solver holds for all levels (two sets of populations, flags and boundary data)",
        },
    ];
    let checks: Vec<MeshCheck> = rows.into_iter().map(crate::mesh::check).collect();
    let levels: Vec<Value> = grids.iter().map(|g| json!({"grid": g.dims(), "cell_size": g.dx, "cells": g.n()})).collect();
    let e = [0, 1, 2].map(|a| to[a] - from[a]);
    Ok(json!({
        "mesh": name,
        "type": case.meshes.by_name(name).map_or("", |m| m.kind.describe()),
        "checked": crate::mesh::LATTICE_MADE_BY_RUN,
        "generated": false,
        "cells": n,
        "grid": coarse.dims(),
        "cell_size": fine.dx,
        "levels": levels,
        "memory_bytes": bytes,
        "extents": extents_json(from, to),
        "checks": crate::mesh::checks_json(&checks),
        "ok": n > 0,
        "fit_to_run": n > 0,
        "to_look_at": Vec::<String>::new(),
        "patches": [],
        "warnings": [],
        "worst_cells": [],
        "worst_lines": [],
        "summary": format!("mesh \"{name}\": {} cells in {} level{}, finest cells of {}, {:.2} GB, extents {}", count(n), grids.len(), if grids.len() == 1 { "" } else { "s" }, length(fine.dx), bytes as f64 / 1e9, extents_text(e)),
    }))
}

/// A count to read: 1200, 41.6 k, 1.24 M.
pub fn count(n: usize) -> String {
    let x = n as f64;
    if n < 10_000 {
        n.to_string()
    } else if n < 1_000_000 {
        format!("{:.1} k", x / 1e3)
    } else {
        format!("{:.2} M", x / 1e6)
    }
}
