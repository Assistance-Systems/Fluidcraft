// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tables (Tools > Tables), of two kinds.
//!
//! File tables: `table.import`, `table.reload`, `table.get`, `table.set_unit` and
//! `monitor.table_series`. A file table is measured data from a CSV file (a towing-tank run, a
//! wind-tunnel traverse) kept with the case; a plot draws a column pair of it beside the
//! reports, so measurements and results share the axes. Renaming, copying and deleting a table
//! are `object.rename`, `object.duplicate` and `object.delete` with kind `table`.
//!
//! Extracted tables (`table.add` with `extract`): the values of several fields on boundaries
//! and derived parts, one row per face centre, cell centre or vertex with its X, Y and Z, read
//! from a run's fields when it is extracted (`table.extract`) and written as CSV with the units
//! in the headings (`table.export`; also one numbered file per saved step), as STAR-CCM+'s XYZ
//! internal table is extracted and exported and Fluent exports solution data on surfaces.
//!
//! Where the rows are:
//! - face centres: a boundary's faces with the values carried there from the cells beside them
//!   (with their gradients, as the scenes draw smooth colours); a derived surface's pieces, one
//!   per cell it cuts, at the middle of the piece, with that cell's values;
//! - cell centres: the cells beside a boundary, the cells a derived part passes through;
//! - vertices: the corners of a boundary's faces or of a derived surface's triangles, with the
//!   values the scenes colour them by.
//!
//! Line and point probes give their points (cell centres: the cells they lie in).

use crate::commands::{bad, io, resolve, ApiError, Output};
use crate::export;
use crate::session::Session;
use fluidcraft::case::{node_path, Case, Kind};
use fluidcraft_case::scene::{Component, DerivedPart, FieldRef, PartShape};
use fluidcraft_case::table::{self, Extract, ExtractAt, Table, TableSeries};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_post::geom::{Frame, Valued};
use fluidcraft_post::interp::{self, Location, Sampler};
use fluidcraft_post::scene::{part_values, Built, Geometry, Parts};
use fluidcraft_post::{Evaluator, FieldSet, TriSurface, Values, ZoneMesh};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};
use std::cell::OnceCell;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

/// A table's rows as extracted: X, Y, Z and a column per field.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Rows {
    /// Column names without units: "X", "Y", "Z", then each field's label ("Velocity: x").
    pub columns: Vec<String>,
    /// The SI unit of each column ("" for a number without one).
    pub units: Vec<String>,
    /// A value per column (NaN where a field has none there).
    pub rows: Vec<Vec<f64>>,
    /// What to know: parts that are empty or not in the solution, places outside the flow.
    pub notes: Vec<String>,
}

impl Rows {
    /// The headings with their units: "X [m]", "Pressure [Pa]", "Volume fraction".
    pub fn headings(&self) -> Vec<String> {
        self.columns.iter().zip(&self.units).map(|(c, u)| if u.is_empty() { c.clone() } else { format!("{c} [{u}]") }).collect()
    }

    /// The table as text, `sep` between the values: the headings, then a line per row (a
    /// missing value is left empty). CSV with ',', a spreadsheet's paste with a tab.
    pub fn text(&self, sep: char) -> String {
        let cell = |h: &str| if h.contains(sep) || h.contains('"') { format!("\"{}\"", h.replace('"', "\"\"")) } else { h.to_string() };
        let mut out = self.headings().iter().map(|h| cell(h)).collect::<Vec<_>>().join(&sep.to_string());
        out.push('\n');
        for r in &self.rows {
            let line: Vec<String> = r.iter().map(|v| if v.is_finite() { format!("{v}") } else { String::new() }).collect();
            out.push_str(&line.join(&sep.to_string()));
            out.push('\n');
        }
        out
    }
}

/// What every part of one extraction reads from.
struct Cx<'a> {
    case: &'a Case,
    set: &'a FieldSet,
    ev: &'a Evaluator<'a>,
    x: &'a Extract,
    /// Per field: its cell values in each zone (None where the zone has none).
    cols: Vec<Vec<Option<Vec<f64>>>>,
    defs: Vec<DerivedPart>,
    meshes: Vec<Geometry>,
    geometry: Vec<Geometry>,
    /// Finds the drawn cell a point lies in (made when first needed: it costs a pass over the mesh).
    locator: OnceCell<Sampler<1>>,
    /// Per field, its values at any point (made when first needed).
    samplers: OnceCell<Vec<Sampler<1>>>,
}

impl Cx<'_> {
    /// The values of every field in cell `cell` of zone `zone`.
    fn cell_values(&self, zone: usize, cell: usize) -> impl Iterator<Item = f64> + '_ {
        self.cols.iter().map(move |z| z.get(zone).and_then(|v| v.as_ref()).map_or(f64::NAN, |v| v[cell]))
    }

    /// The centre of a cell, in the global frame.
    fn cell_centre(&self, zone: usize, cell: usize) -> [f64; 3] {
        let z = &self.set.zones[zone];
        Frame::new(&z.transform).to_global(z.mesh.cell_centre(cell))
    }

    fn parts(&self) -> Parts<'_> {
        Parts { defs: &self.defs, meshes: &self.meshes }
    }

    fn locator(&self) -> &Sampler<1> {
        self.locator.get_or_init(|| fluidcraft_post::parts::locator(self.set))
    }

    fn samplers(&self) -> &[Sampler<1>] {
        self.samplers.get_or_init(|| self.cols.iter().map(|c| Sampler::from_cells(self.set, c)).collect())
    }
}

/// The rows of extraction `x` from `set`, with the case's field functions and derived parts.
pub fn extract(case: &Case, set: &FieldSet, x: &Extract) -> Result<Rows, String> {
    if x.parts.is_empty() {
        return Err("the table has no parts: name boundaries or derived parts in its parts".into());
    }
    if x.fields.is_empty() {
        return Err("the table has no fields: name the fields to read in its fields (\"Pressure\", …)".into());
    }
    let functions = crate::scenes::functions(case);
    let ev = Evaluator::new(set, &functions);
    let mut cols = vec![];
    for f in &x.fields {
        let mut per_zone = vec![];
        let mut err = None;
        for (zi, z) in set.zones.iter().enumerate() {
            match ev.scalar(zi, f) {
                Ok(v) if v.len() == z.n_cells() => per_zone.push(Some(v)),
                Ok(v) => {
                    err.get_or_insert_with(|| format!("\"{}\" has {} values for the {} cells of {}", f.label(), v.len(), z.n_cells(), z.name));
                    per_zone.push(None);
                }
                Err(e) => {
                    err.get_or_insert(e);
                    per_zone.push(None);
                }
            }
        }
        if per_zone.iter().all(Option::is_none) {
            return Err(err.unwrap_or_else(|| format!("no field \"{}\" in this solution", f.label())));
        }
        cols.push(per_zone);
    }
    let mut out = Rows { columns: ["X", "Y", "Z"].map(String::from).to_vec(), units: vec!["m".into(); 3], ..Default::default() };
    for f in &x.fields {
        out.columns.push(f.label());
        out.units.push(ev.unit(&f.name));
    }
    let cx = Cx {
        case,
        set,
        ev: &ev,
        x,
        cols,
        defs: crate::scenes::derived_parts(case),
        meshes: crate::scenes::part_meshes(case),
        geometry: crate::scenes::part_geometry(case),
        locator: OnceCell::new(),
        samplers: OnceCell::new(),
    };
    for name in &x.parts {
        let before = out.rows.len();
        let mut notes = vec![];
        match case.derived_parts.by_name(name) {
            Some(p) => derived(&cx, p, &mut out.rows, &mut notes)?,
            None => boundary(&cx, name, &mut out.rows, &mut notes),
        }
        if out.rows.len() == before && notes.is_empty() {
            notes.push(format!("\"{name}\" gave no rows"));
        }
        out.notes.extend(notes);
    }
    Ok(out)
}

/// The surfaces a boundary-like name stands for: a boundary of the setup's (in any region) is
/// its surfaces; any name is also taken as it is (a part's surface "Part/surface", a patch of
/// an imported mesh, a wind tunnel's part).
fn surfaces_of(case: &Case, name: &str) -> Vec<String> {
    let mut v: Vec<String> = case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).filter(|b| b.name == name).flat_map(|b| b.surfaces.iter().cloned()).collect();
    if !v.iter().any(|s| s == name) {
        v.push(name.to_string());
    }
    v
}

/// The rows of a boundary: the faces of the patches it stands for in each polyhedral zone, and
/// on a lattice the parts drawn on it.
fn boundary(cx: &Cx, name: &str, rows: &mut Vec<Vec<f64>>, notes: &mut Vec<String>) {
    let names = surfaces_of(cx.case, name);
    let mut found = false;
    for (zi, zone) in cx.set.zones.iter().enumerate() {
        let ZoneMesh::Poly(mesh) = &zone.mesh else { continue };
        let own = mesh.owner();
        let picked: Vec<_> = mesh.patches().iter().filter(|p| names.contains(&p.name)).collect();
        found |= !picked.is_empty();
        let faces: Vec<usize> = picked.iter().flat_map(|p| p.faces()).filter(|f| zone.drawn(own[*f])).collect();
        if !faces.is_empty() {
            poly_rows(cx, zi, mesh, &faces, rows);
        }
    }
    // a lattice draws the parts on itself: a surface "Part/…" is drawn as its part
    if cx.set.zones.iter().any(|z| matches!(z.mesh, ZoneMesh::Lattice { .. })) {
        let on = |g: &Geometry| names.iter().any(|n| *n == g.name || g.also.contains(n) || n.split('/').next() == Some(g.name.as_str()));
        let parts: Vec<String> = cx.geometry.iter().filter(|g| on(g)).map(|g| g.name.clone()).collect();
        if !parts.is_empty() {
            found = true;
            lattice_rows(cx, name, &parts, rows, notes);
        }
    }
    if !found {
        notes.push(format!("No boundary or surface \"{name}\" in this solution"));
    }
}

/// The rows of parts drawn on a lattice: their own triangles, which lie in the solid cells, with
/// the values the scenes colour them by; at cell centres the fluid cells beside them.
fn lattice_rows(cx: &Cx, name: &str, parts: &[String], rows: &mut Vec<Vec<f64>>, notes: &mut Vec<String>) {
    // the lattice zones' values only: polyhedral zones are read face by face
    let lattice = |col: &Vec<Option<Vec<f64>>>| -> Vec<Option<Vec<f64>>> { cx.set.zones.iter().zip(col).map(|(z, c)| c.clone().filter(|_| matches!(z.mesh, ZoneMesh::Lattice { .. }))).collect() };
    let n = if cx.x.at == ExtractAt::CellCentres { 1 } else { cx.cols.len() };
    let builds: Vec<Valued<TriSurface>> = cx.cols[..n].iter().map(|c| fluidcraft_post::surface::surfaces(cx.set, parts, &cx.geometry, Some(&lattice(c)), false).surface).collect();
    let Some(t) = builds.first() else { return };
    let pos = |i: u32| t.prim.positions[i as usize].map(f64::from);
    match cx.x.at {
        ExtractAt::Vertices => vertex_rows(&builds, rows),
        // each triangle at its middle, with the mean of its corners
        ExtractAt::FaceCentres => {
            for tri in t.prim.indices.as_chunks::<3>().0 {
                let [a, b, c] = tri.map(pos);
                let mut row = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0).to_vec();
                row.extend(builds.iter().map(|v| tri.iter().map(|i| v.values.get(*i as usize).copied().unwrap_or(f64::NAN)).sum::<f64>() / 3.0));
                rows.push(row);
            }
        }
        // the fluid cell just off each triangle, along its normal (out of the part)
        ExtractAt::CellCentres => {
            let h = cx.set.zones.iter().filter_map(|z| if let ZoneMesh::Lattice { spacing, .. } = z.mesh { Some(spacing) } else { None }).fold(f64::INFINITY, f64::min);
            let (mut seen, mut hint, mut none) = (HashSet::new(), None, 0);
            for tri in t.prim.indices.as_chunks::<3>().0 {
                let [a, b, c] = tri.map(pos);
                let mid = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0);
                let nrm = fluidcraft_post::geom::cross(fluidcraft_post::geom::sub(b, a), fluidcraft_post::geom::sub(c, a));
                let len = fluidcraft_post::geom::norm(nrm);
                if !(len > 0.0 && h.is_finite()) {
                    continue;
                }
                let off = |k: f64| [0, 1, 2].map(|i| mid[i] + nrm[i] / len * k * h);
                match [0.5, 1.0, 1.5].into_iter().find_map(|k| cx.locator().locate(off(k), hint)) {
                    Some(at) => {
                        hint = Some(at);
                        if seen.insert((at.zone, at.cell)) {
                            let mut row = cx.cell_centre(at.zone, at.cell).to_vec();
                            row.extend(cx.cell_values(at.zone, at.cell));
                            rows.push(row);
                        }
                    }
                    None => none += 1,
                }
            }
            if none > 0 {
                notes.push(format!("\"{name}\": {none} of its triangles have no fluid cell beside them"));
            }
        }
    }
}

/// A row per vertex of a surface built once per field, with that field's values at them.
fn vertex_rows(builds: &[Valued<TriSurface>], rows: &mut Vec<Vec<f64>>) {
    let Some(t) = builds.first() else { return };
    for (i, p) in t.prim.positions.iter().enumerate() {
        let mut row = p.map(f64::from).to_vec();
        row.extend(builds.iter().map(|b| b.values.get(i).copied().unwrap_or(f64::NAN)));
        rows.push(row);
    }
}

/// The rows of `faces` of polyhedral zone `zi`.
fn poly_rows(cx: &Cx, zi: usize, mesh: &PolyMesh, faces: &[usize], rows: &mut Vec<Vec<f64>>) {
    let zone = &cx.set.zones[zi];
    let frame = Frame::new(&zone.transform);
    if cx.x.at == ExtractAt::CellCentres {
        let own = mesh.owner();
        let mut seen = vec![false; mesh.n_cells()];
        for &f in faces {
            let c = own[f];
            if !std::mem::replace(&mut seen[c], true) {
                let mut row = cx.cell_centre(zi, c).to_vec();
                row.extend(cx.cell_values(zi, c));
                rows.push(row);
            }
        }
        return;
    }
    let at_faces = cx.x.at == ExtractAt::FaceCentres;
    let (mut need_p, mut need_f) = (vec![false; mesh.n_points()], vec![false; mesh.n_faces()]);
    let mut points = vec![];
    for &f in faces {
        need_f[f] = true;
        for &p in mesh.face(f) {
            if !std::mem::replace(&mut need_p[p], true) {
                points.push(p);
            }
        }
    }
    let places: &[usize] = if at_faces { faces } else { &points };
    // per field, its values there: carried from the cells as the scenes draw them
    let values: Vec<Vec<f64>> = cx
        .cols
        .iter()
        .map(|z| match &z[zi] {
            Some(v) => {
                let c = interp::corners(zone, v.as_chunks::<1>().0, Some(&need_p), Some(&need_f), at_faces);
                places.iter().map(|&i| if at_faces { c.faces[i][0] } else { c.points[i][0] }).collect()
            }
            None => vec![f64::NAN; places.len()],
        })
        .collect();
    for (k, &i) in places.iter().enumerate() {
        let at = if at_faces { mesh.face_centres()[i] } else { mesh.points()[i] };
        let mut row = frame.to_global(at).to_vec();
        row.extend(values.iter().map(|v| v[k]));
        rows.push(row);
    }
}

/// The rows of a derived part.
fn derived(cx: &Cx, p: &DerivedPart, rows: &mut Vec<Vec<f64>>, notes: &mut Vec<String>) -> Result<(), String> {
    match &p.shape {
        PartShape::Point { at } => points_rows(cx, &p.name, &[*at], rows, notes),
        PartShape::Line { from, to, points } => points_rows(cx, &p.name, &fluidcraft_post::parts::line_points(*from, *to, *points), rows, notes),
        _ => {
            // the shape once, with each field at its vertices when the rows are there
            let n = if cx.x.at == ExtractAt::Vertices { cx.x.fields.len() } else { 1 };
            let mut builds = vec![];
            for f in &cx.x.fields[..n] {
                let (built, said) = part_values(cx.set, cx.ev, &cx.geometry, cx.parts(), &p.name, f)?;
                notes.extend(said.into_iter().map(|m| format!("{}: {m}", p.name)));
                match built {
                    Built::Surface(t, _) => builds.push(t),
                    Built::Lines(_) => return Err(format!("\"{}\" is not a surface", p.name)),
                }
            }
            surface_rows(cx, &p.name, &builds, rows, notes);
        }
    }
    Ok(())
}

/// The rows of a triangulated surface: `builds` has the surface once per field (with that
/// field's values at its vertices) for rows at vertices, else once.
fn surface_rows(cx: &Cx, name: &str, builds: &[Valued<TriSurface>], rows: &mut Vec<Vec<f64>>, notes: &mut Vec<String>) {
    let Some(t) = builds.first() else { return };
    let pos = |i: u32| t.prim.positions[i as usize].map(f64::from);
    if cx.x.at == ExtractAt::Vertices {
        vertex_rows(builds, rows);
        return;
    }
    // the triangles by the cell they lie in: a piece per cell, at the middle of its triangles
    let mut pieces: Vec<(Location, f64, [f64; 3])> = vec![];
    let mut index: HashMap<(usize, usize), usize> = HashMap::new();
    let (mut hint, mut outside) = (None, 0);
    for tri in t.prim.indices.as_chunks::<3>().0 {
        let [a, b, c] = tri.map(pos);
        let mid = [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0);
        let area = 0.5 * fluidcraft_post::geom::norm(fluidcraft_post::geom::cross(fluidcraft_post::geom::sub(b, a), fluidcraft_post::geom::sub(c, a)));
        let Some(at) = cx.locator().locate(mid, hint) else {
            outside += 1;
            continue;
        };
        hint = Some(at);
        let k = *index.entry((at.zone, at.cell)).or_insert_with(|| {
            pieces.push((at, 0.0, [0.0; 3]));
            pieces.len() - 1
        });
        let piece = &mut pieces[k];
        piece.1 += area;
        for (s, m) in piece.2.iter_mut().zip(mid) {
            *s += area * m;
        }
    }
    for (at, area, sum) in pieces {
        let p = if cx.x.at == ExtractAt::CellCentres || area <= 0.0 { cx.cell_centre(at.zone, at.cell) } else { sum.map(|s| s / area) };
        let mut row = p.to_vec();
        row.extend(cx.cell_values(at.zone, at.cell));
        rows.push(row);
    }
    if outside > 0 {
        notes.push(format!("\"{name}\": {outside} of its triangles lie outside the flow and are left out"));
    }
}

/// The rows of the points of a line or point probe: the values there, or the cells they lie in.
fn points_rows(cx: &Cx, name: &str, points: &[[f64; 3]], rows: &mut Vec<Vec<f64>>, notes: &mut Vec<String>) {
    let mut outside = 0;
    if cx.x.at == ExtractAt::CellCentres {
        let mut seen = HashSet::new();
        let mut hint = None;
        for p in points {
            match cx.locator().locate(*p, hint) {
                Some(at) => {
                    hint = Some(at);
                    if seen.insert((at.zone, at.cell)) {
                        let mut row = cx.cell_centre(at.zone, at.cell).to_vec();
                        row.extend(cx.cell_values(at.zone, at.cell));
                        rows.push(row);
                    }
                }
                None => outside += 1,
            }
        }
    } else {
        for p in points {
            if cx.locator().locate(*p, None).is_none() {
                outside += 1;
                continue;
            }
            let mut row = p.to_vec();
            row.extend(cx.samplers().iter().map(|s| s.at(*p).map_or(f64::NAN, |v| v[0])));
            rows.push(row);
        }
    }
    if outside > 0 {
        let what = if points.len() == 1 { "it lies outside the flow".to_string() } else { format!("{outside} of its points lie outside the flow and are left out") };
        notes.push(format!("\"{name}\": {what}"));
    }
}

/// A new extracted table of the main fields (pressure, the velocity's X, Y and Z) on `parts`:
/// named "<part> values" for one part, else "Table", unique in the case.
pub fn new_table(case: &Case, parts: Vec<String>) -> Table {
    let base = match parts.as_slice() {
        [one] => format!("{one} values"),
        _ => "Table".to_string(),
    };
    let fields = vec![FieldRef::new("Pressure"), FieldRef::component("Velocity", Component::X), FieldRef::component("Velocity", Component::Y), FieldRef::component("Velocity", Component::Z)];
    Table::extracted(case.tables.unique_name(&base), parts, fields)
}

fn table<'a>(s: &'a Session, name: &str) -> Result<&'a Table, ApiError> {
    s.case.tables.by_name(name).ok_or_else(|| {
        let names: Vec<&str> = s.case.tables.iter().map(|t| t.name.as_str()).collect();
        bad(if names.is_empty() { format!("there is no table \"{name}\": the case has none (table.import reads one from a CSV file, table.add makes an extracted one)") } else { format!("there is no table \"{name}\"; the tables are {}", names.join(", ")) })
    })
}

/// The extraction of table `name`, or why it has none (it is read from a file).
fn extraction<'a>(t: &'a Table, then: &str) -> Result<&'a Extract, ApiError> {
    t.extraction().ok_or_else(|| bad(format!("table \"{}\" is read from a file, not extracted from the solution: {then}", t.name)))
}

/// Refuse an extracted table where a file table is needed.
fn file_table<'a>(t: &'a Table, then: &str) -> Result<&'a Table, ApiError> {
    match t.extract {
        Some(_) => Err(bad(format!("table \"{}\" is extracted from the solution, not read from a file: {then}", t.name))),
        None => Ok(t),
    }
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableExtract {
    /// The table, by name: an extracted table (table.add makes one).
    pub name: String,
    /// The most rows to return (row_count counts them all); 1000 when left out, 0 for all.
    pub max_rows: Option<usize>,
}

/// The table's head in a reply: where its values come from and what its columns are.
fn head(name: &str, x: &Extract, what: &str, set: &FieldSet, rows: &Rows) -> Value {
    let mut j = json!({"table": name, "source": what, "step": set.step, "time_s": set.time, "at": x.at, "columns": rows.headings(), "row_count": rows.rows.len()});
    if !rows.notes.is_empty() {
        j["notes"] = json!(rows.notes);
    }
    j
}

pub fn table_extract(s: &mut Session, p: TableExtract) -> Result<Output, ApiError> {
    let t = table(s, &p.name)?;
    let x = extraction(t, "table.get gives its rows")?;
    let (what, set) = export::solution(s, x.run, x.step)?;
    let rows = extract(&s.case, &set, x).map_err(bad)?;
    let mut j = head(&p.name, x, &what, &set, &rows);
    let max = match p.max_rows {
        None => 1000,
        Some(0) => usize::MAX,
        Some(n) => n,
    };
    let shown: Vec<Vec<Option<f64>>> = rows.rows.iter().take(max).map(|r| r.iter().map(|v| v.is_finite().then_some(*v)).collect()).collect();
    if shown.len() < rows.rows.len() {
        j["truncated"] = json!(format!("the first {} of {} rows: give max_rows (0 for all) for more, or write them all with table.export", shown.len(), rows.rows.len()));
    }
    j["rows"] = json!(shown);
    Ok(j.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableExport {
    /// The table, by name. A file table is written as the case keeps its copy: a heading per
    /// column with its unit, then its rows.
    pub name: String,
    /// The CSV file to write. Relative paths are taken from the case file's folder.
    pub path: PathBuf,
    /// Write one CSV file per saved step of the table's run (the latest run when it names none)
    /// instead, numbered by step beside `path`: "<file name>_000100.csv", "<file name>_000200.csv", ….
    /// Extracted tables only.
    #[serde(default)]
    pub every_step: bool,
}

fn write(path: &Path, rows: &Rows) -> Result<(), ApiError> {
    std::fs::write(path, rows.text(',')).map_err(|e| ApiError { code: "io", message: format!("{}: {e}", path.display()) })
}

pub fn table_export(s: &mut Session, p: TableExport) -> Result<Output, ApiError> {
    let t = table(s, &p.name)?.clone();
    let mut path = crate::commands::resolve(s, &p.path);
    if path.extension().is_none() {
        path.set_extension("csv");
    }
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| ApiError { code: "io", message: format!("{}: {e}", d.display()) })?;
    }
    let Some(x) = t.extraction() else {
        // a file table: its rows as the case keeps them
        if p.every_step {
            return Err(bad(format!("table \"{}\" is read from a file: every_step is for extracted tables, which read each saved step", t.name)));
        }
        std::fs::write(&path, t.to_csv()).map_err(|e| ApiError { code: "io", message: format!("{}: {e}", path.display()) })?;
        return Ok(json!({"table": t.name, "source": t.source, "columns": t.columns, "row_count": t.rows.len(), "wrote": path}).into());
    };
    if !p.every_step {
        let (what, set) = export::solution(s, x.run, x.step)?;
        let rows = extract(&s.case, &set, x).map_err(bad)?;
        write(&path, &rows)?;
        let mut j = head(&p.name, x, &what, &set, &rows);
        j["wrote"] = json!(path);
        return Ok(j.into());
    }
    let list = export::series(&export::listing(s, None)?, x.run)?;
    let stem = path.file_stem().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| t.name.clone());
    let (mut files, mut steps, mut notes, mut columns) = (vec![], vec![], vec![], vec![]);
    for (i, st) in list.iter().enumerate() {
        let set = export::load(st, &s.case)?;
        let rows = extract(&s.case, &set, x).map_err(|e| bad(format!("{}: {e}", st.describe())))?;
        let tag = st.step.map_or_else(|| format!("{i:04}"), |n| format!("{n:06}"));
        let file = path.with_file_name(format!("{stem}_{tag}.csv"));
        write(&file, &rows)?;
        steps.push(json!({"step": st.step, "time_s": set.time, "file": file, "row_count": rows.rows.len()}));
        files.push(file);
        notes.extend(rows.notes.iter().cloned());
        columns = rows.headings();
    }
    notes.sort();
    notes.dedup();
    let run = list[0].run.map_or("–".into(), |r| r.to_string());
    let mut j = json!({"table": p.name, "source": format!("every saved step of run {run}"), "at": x.at, "columns": columns, "wrote": files, "steps": steps});
    if !notes.is_empty() {
        j["notes"] = json!(notes);
    }
    Ok(j.into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableImport {
    /// The CSV file (comma, semicolon, tab or space separated; `#` lines are comments). The
    /// first line with words in it names the columns: `X [m]` or `X (m)` gives the name X and the
    /// unit m. A file of numbers has "Column 1", "Column 2", ... Relative paths are taken from the
    /// case file's folder. A copy is kept in the case folder (`tables/<name>.csv`) when the case is saved.
    pub path: std::path::PathBuf,
    /// The table's name; left out: the file's name without its extension.
    #[serde(default)]
    pub name: Option<String>,
    /// The column separator when the guess is wrong: ",", ";", "tab" or "space".
    #[serde(default)]
    pub delimiter: Option<String>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableReload {
    /// The table to read again.
    pub name: String,
    /// Read this file instead of the one it was imported from (the file moved).
    #[serde(default)]
    pub path: Option<std::path::PathBuf>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableGet {
    pub name: String,
    /// The first row to give (0 is the first); default 0.
    #[serde(default)]
    pub from: Option<usize>,
    /// How many rows at most; default 1000.
    #[serde(default)]
    pub limit: Option<usize>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableSetUnit {
    pub name: String,
    /// The column.
    pub column: String,
    /// Its unit as text, e.g. "m/s" or "N"; empty for none. It labels plots; the numbers are not converted.
    pub unit: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MonitorTableSeries {
    /// The plot (`plots/<name>` in the tree).
    pub name: String,
    /// The table.
    pub table: String,
    /// The column on the horizontal axis; left out: the table's first column.
    #[serde(default)]
    pub x: Option<String>,
    /// The column drawn; left out: the table's second column.
    #[serde(default)]
    pub y: Option<String>,
    /// Take the series out of the plot instead.
    #[serde(default)]
    pub remove: bool,
}

fn delimiter(word: &str) -> Result<&'static str, ApiError> {
    Ok(match word.trim().to_lowercase().as_str() {
        "," | "comma" => ",",
        ";" | "semicolon" => ";",
        "\t" | "tab" => "\t",
        " " | "space" | "whitespace" => " ",
        _ => return Err(bad(format!("delimiter \"{word}\": use \",\", \";\", \"tab\" or \"space\""))),
    })
}

fn read(path: &Path, delim: Option<&str>) -> Result<table::Parsed, ApiError> {
    let text = std::fs::read_to_string(path).map_err(|e| io(format!("{}: {e}", path.display())))?;
    table::parse(&text, delim).map_err(|e| bad(format!("{}: {e}", path.display())))
}

fn summary(t: &Table) -> Value {
    json!({"name": t.name, "node": node_path(Kind::Table, &t.name).0, "file": t.file, "source": t.source, "columns": t.columns, "rows": t.rows.len()})
}

pub fn table_import(s: &mut Session, p: TableImport) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let delim = p.delimiter.as_deref().map(delimiter).transpose()?;
    let parsed = read(&path, delim)?;
    let stem = path.file_stem().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
    let name = p.name.unwrap_or(stem);
    let source = std::path::absolute(&path).unwrap_or(path);
    let t = Table::from_parsed(name.trim(), &source.to_string_lossy(), parsed);
    let i = s.case.tables.add(t);
    // two tables with names that differ only in odd characters must not share a copy
    let used = s.case.tables.0[..i].iter().any(|o| o.file == s.case.tables.0[i].file);
    if used {
        let t = &mut s.case.tables.0[i];
        t.file = std::path::PathBuf::from("tables").join(format!("{}_{}.csv", table::file_stem(&t.name), i + 1));
    }
    Ok(summary(&s.case.tables.0[i]).into())
}

pub fn table_reload(s: &mut Session, p: TableReload) -> Result<Output, ApiError> {
    let i = s.case.tables.find(&p.name).ok_or_else(|| bad(format!("no table named \"{}\"", p.name)))?;
    file_table(&s.case.tables.0[i], "table.extract reads it again")?;
    let source = match &p.path {
        Some(q) => resolve(s, q),
        None if s.case.tables.0[i].source.is_empty() => return Err(bad("the table has no source file: give `path`")),
        None => std::path::PathBuf::from(&s.case.tables.0[i].source),
    };
    let t = &s.case.tables.0[i];
    let delim = (t.delimiter != ",").then(|| t.delimiter.clone());
    // the file as it is now; a changed delimiter is found again
    let parsed = read(&source, delim.as_deref()).or_else(|_| read(&source, None))?;
    let t = &mut s.case.tables.0[i];
    let (before, was) = (t.rows.len(), t.columns.len());
    t.reload(parsed);
    if p.path.is_some() {
        t.source = std::path::absolute(&source).unwrap_or(source).to_string_lossy().into_owned();
    }
    let mut r = summary(t);
    r["rows_before"] = json!(before);
    r["columns_changed"] = json!(was != t.columns.len());
    Ok(r.into())
}

pub fn table_get(s: &mut Session, p: TableGet) -> Result<Output, ApiError> {
    let t = s.case.tables.by_name(&p.name).ok_or_else(|| bad(format!("no table named \"{}\"", p.name)))?;
    let t = file_table(t, "the case keeps no rows of it, table.extract reads them")?;
    let from = p.from.unwrap_or(0);
    let limit = p.limit.unwrap_or(1000);
    let rows: Vec<&Vec<f64>> = t.rows.iter().skip(from).take(limit).collect();
    let mut r = summary(t);
    r["from"] = json!(from);
    r["data"] = json!(rows);
    Ok(r.into())
}

pub fn table_set_unit(s: &mut Session, p: TableSetUnit) -> Result<Output, ApiError> {
    let i = s.case.tables.find(&p.name).ok_or_else(|| bad(format!("no table named \"{}\"", p.name)))?;
    file_table(&s.case.tables.0[i], "its units are its fields'")?;
    let t = &mut s.case.tables.0[i];
    let k = t.column(&p.column).ok_or_else(|| bad(format!("table \"{}\" has no column \"{}\": its columns are {}", p.name, p.column, t.columns.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "))))?;
    t.columns[k].unit = p.unit.trim().to_string();
    Ok(summary(t).into())
}

pub fn monitor_table_series(s: &mut Session, p: MonitorTableSeries) -> Result<Output, ApiError> {
    let m = s.case.monitors.find(&p.name).ok_or_else(|| bad(format!("no plot named \"{}\"", p.name)))?;
    let t = s.case.tables.by_name(&p.table).ok_or_else(|| bad(format!("no table named \"{}\"", p.table)))?;
    let t = file_table(t, "the case keeps no rows of it to plot; plots draw tables read from a file (table.import)")?;
    let col = |w: &Option<String>, default: usize| -> Result<String, ApiError> {
        match w {
            Some(n) => t.column(n).map(|k| t.columns[k].name.clone()).ok_or_else(|| bad(format!("table \"{}\" has no column \"{n}\": its columns are {}", t.name, t.columns.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", ")))),
            None => t.columns.get(default).map(|c| c.name.clone()).ok_or_else(|| bad(format!("table \"{}\" has too few columns: name them", t.name))),
        }
    };
    let series = TableSeries { table: t.name.clone(), x: col(&p.x, 0)?, y: col(&p.y, 1)? };
    let mon = s.case.monitors.get_mut(m).unwrap();
    if mon.residuals {
        return Err(bad("a residual plot draws residuals only"));
    }
    if p.remove {
        let n = mon.tables.len();
        mon.tables.retain(|x| *x != series);
        if mon.tables.len() == n {
            return Err(bad(format!("plot \"{}\" does not draw {}", p.name, series.label())));
        }
    } else if !mon.tables.contains(&series) {
        mon.tables.push(series);
    }
    Ok(json!({"plot": p.name, "tables": mon.tables, "node": node_path(Kind::Monitor, &p.name).0}).into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csv_has_units_in_its_headings_and_leaves_missing_values_empty() {
        let r = Rows {
            columns: vec!["X".into(), "Y".into(), "Z".into(), "Pressure".into(), "Volume fraction, water".into()],
            units: vec!["m".into(), "m".into(), "m".into(), "Pa".into(), "".into()],
            rows: vec![vec![0.5, 1.0, -2.0, 101325.0, f64::NAN]],
            notes: vec![],
        };
        assert_eq!(r.text(','), "X [m],Y [m],Z [m],Pressure [Pa],\"Volume fraction, water\"\n0.5,1,-2,101325,\n");
        assert_eq!(r.text('\t').lines().next(), Some("X [m]\tY [m]\tZ [m]\tPressure [Pa]\tVolume fraction, water"));
    }

    #[test]
    fn delimiter_words() {
        assert_eq!(delimiter("Tab").unwrap(), "\t");
        assert!(delimiter("pipe").is_err());
    }
}
