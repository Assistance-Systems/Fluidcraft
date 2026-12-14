// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow field for ParaView and other programs (`export.vtk`), from any solution: the run in
//! memory, the saved state opened for looking at, or any saved state of any run (its latest, a
//! step, or every saved step as a time series that a `.pvd` collection holds together), as
//! STAR-CCM+ exports any saved state of its solution history and Fluent any data file read.
//!
//! Any field the scenes colour by can go in: the solver's, the derived ones (vorticity,
//! Q-criterion, pressure coefficient, …) and the case's field functions, computed before they
//! are written. The case's derived parts (sections, isosurfaces, thresholds, lines, points) and
//! the streamlines of its field scenes go into `.vtp` files beside it, with the same fields at
//! their points; surfaces also as STL for CAD.

use crate::commands::{bad, ApiError, Output};
use crate::fields::{self, FieldSet, PointArray, PolyData, PvdEntry};
use crate::session::Session;
use crate::states::{self, SavedState, StateKind};
use fluidcraft::case::{Case, SceneKind};
use fluidcraft_case::scene::{Component, FieldRef, PartShape};
use fluidcraft_post::scene::{part_values, Built, Parts};
use fluidcraft_post::{Evaluator, FieldKind};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn state(m: impl Into<String>) -> ApiError {
    ApiError { code: "state", message: m.into() }
}

fn io(m: impl Into<String>) -> ApiError {
    ApiError { code: "io", message: m.into() }
}

/// Which saved step of a run to write.
#[derive(Deserialize, JsonSchema, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(untagged)]
pub enum StepArg {
    /// A time step (iteration) the run saved.
    Step(u64),
    /// "latest": the run's latest saved state; "all": every step the run saved, one file each,
    /// with a .pvd collection that ParaView plays as a time series.
    Word(StepWord),
}

#[derive(Deserialize, JsonSchema, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum StepWord {
    Latest,
    All,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ExportVtk {
    /// Where to write. The extension is set to what is written: .vtu (one finite-volume zone),
    /// .vtm with a folder of pieces (several zones), .vti (a lattice zone), .vtk (a lattice
    /// Boltzmann run in memory, written by its solver), .pvd with a folder of files (a time
    /// series). Relative paths are taken from the case file's folder.
    pub path: PathBuf,
    /// The run whose saved fields to write (its number in results.list). Without run, step or
    /// file the solution at hand is written: the saved state opened with results.open, else the
    /// run in memory, else the latest saved state of the latest run.
    pub run: Option<u32>,
    /// The saved step of that run (of the latest run when run is left out): a time step number,
    /// "latest" (the default) or "all" (every saved step: a ParaView time series).
    pub step: Option<StepArg>,
    /// A saved state's file (from results.states) instead of run and step.
    pub file: Option<PathBuf>,
    /// The folder of the saved states when it is not the case's output folder (another case's,
    /// a run's or a program's, as for results.states).
    pub folder: Option<PathBuf>,
    /// The fields to write, by name: solver fields ("Velocity", "Pressure"), derived fields
    /// ("Vorticity", "Q-criterion", "Pressure coefficient") and field functions, computed before
    /// they are written. Left out: every field the solver saved.
    pub fields: Option<Vec<String>>,
    /// Derived parts to write as well, by name, each as a .vtp file next to the flow field
    /// (surfaces as triangles, line probes as lines, point probes as points) with the fields at
    /// its points; "Scene/Displayer" names a field scene's streamlines, written as lines.
    pub parts: Option<Vec<String>>,
    /// Also write each surface part as an STL file (triangles in metres), for CAD.
    pub stl: Option<bool>,
}

/// The solution to write.
enum Source {
    /// The run in memory, written by its solver as it always was (a lattice run's legacy file).
    Solver,
    /// One solution: what it is, in words, and its fields.
    One(String, Arc<FieldSet>),
    /// Every saved step of a run, oldest first.
    Series(Vec<SavedState>),
}

/// The saved states of `folder` (the case's output folder when None).
pub(crate) fn listing(s: &Session, folder: Option<&Path>) -> Result<states::Listing, ApiError> {
    let dir = folder.map(|f| crate::commands::resolve(s, f)).unwrap_or_else(|| s.output_dir());
    states::list(&dir).map_err(state)
}

/// A saved state's fields, with the reference values of its run, and the case's where the run
/// kept none ([`states::load`]).
pub(crate) fn load(st: &SavedState, case: &Case) -> Result<Arc<FieldSet>, ApiError> {
    states::load(st, Some(case), &|m| eprintln!("fluidcraft: {m}")).map(Arc::new).map_err(io)
}

/// One state per saved step of `run` (the latest run when None), the one that opens fastest
/// where a step has several (fields before a .vtu, before a restart file), oldest first.
pub(crate) fn series(l: &states::Listing, run: Option<u32>) -> Result<Vec<SavedState>, ApiError> {
    let run = run.or_else(|| l.states.iter().filter_map(|s| s.run).max());
    let rank = |s: &SavedState| match s.kind {
        StateKind::Fields => 0,
        StateKind::Vtu => 1,
        StateKind::Restart => 2,
    };
    let mut v: Vec<SavedState> = vec![];
    for st in l.states.iter().filter(|s| s.run == run) {
        let same = |x: &SavedState| x.step == st.step && x.time == st.time;
        match v.iter_mut().find(|x| same(x)) {
            Some(x) if rank(st) < rank(x) => *x = st.clone(),
            Some(_) => {}
            None => v.push(st.clone()),
        }
    }
    if v.is_empty() {
        return Err(state(match run {
            Some(r) => format!("run {r} has no saved states (results.states lists them)"),
            None => "there are no saved states: run the case first".into(),
        }));
    }
    v.sort_by(|a, b| a.time.total_cmp(&b.time).then(a.step.cmp(&b.step)));
    Ok(v)
}

/// The fields of `run` at `step` (its latest when None; the latest run when `run` is None)
/// when either is given, else the solution at hand: the saved state opened, the run in memory,
/// the latest saved state. With what it is, in words.
pub(crate) fn solution(s: &Session, run: Option<u32>, step: Option<u64>) -> Result<(String, Arc<FieldSet>), ApiError> {
    if run.is_some() || step.is_some() {
        let l = listing(s, None)?;
        let st = states::pick(&l, run, step, None).map_err(bad)?.clone();
        return Ok((st.describe(), load(&st, &s.case)?));
    }
    if let Some(o) = &s.opened {
        return Ok((format!("{} (the saved state opened)", o.state.describe()), o.fields.clone()));
    }
    if let Some(r) = &s.run {
        return Ok(("the run in memory".into(), r.fields().map_err(state)?));
    }
    let l = listing(s, None).map_err(|e| state(format!("no flow field: run the case first (run.start), or open a saved state ({})", e.message)))?;
    let st = states::pick(&l, None, None, None).map_err(state)?.clone();
    Ok((st.describe(), load(&st, &s.case)?))
}

fn source(s: &Session, p: &ExportVtk) -> Result<Source, ApiError> {
    let saved = p.run.is_some() || p.step.is_some() || p.file.is_some() || p.folder.is_some();
    if saved {
        let l = listing(s, p.folder.as_deref())?;
        if p.step == Some(StepArg::Word(StepWord::All)) {
            if p.file.is_some() {
                return Err(bad("step \"all\" writes every saved step of a run: give run (or nothing for the latest run), not file"));
            }
            return series(&l, p.run).map(Source::Series);
        }
        let step = match p.step {
            Some(StepArg::Step(n)) => Some(n),
            _ => None,
        };
        let st = states::pick(&l, p.run, step, p.file.as_deref()).map_err(bad)?.clone();
        let set = load(&st, &s.case)?;
        return Ok(Source::One(st.describe(), set));
    }
    if let Some(o) = &s.opened {
        return Ok(Source::One(format!("{} (the saved state opened)", o.state.describe()), o.fields.clone()));
    }
    if let Some(r) = &s.run {
        if p.fields.is_none() && p.parts.is_none() {
            return Ok(Source::Solver);
        }
        return Ok(Source::One("the run in memory".into(), r.fields().map_err(state)?));
    }
    // no run in memory: the latest saved state, as a reopened case shows it
    let l = listing(s, None).map_err(|e| state(format!("no flow field to write: run the case first (run.start), or open a saved state ({})", e.message)))?;
    let st = states::pick(&l, None, None, None).map_err(state)?.clone();
    let set = load(&st, &s.case)?;
    Ok(Source::One(st.describe(), set))
}

/// What the parts and fields of an export are, worked out once for every step.
struct Plan<'a> {
    case: &'a Case,
    fields: Option<Vec<String>>,
    parts: Vec<String>,
    stl: bool,
}

/// The fields of `set` to write (the solver's when none were asked for), and the set holding
/// exactly those.
fn select(plan: &Plan, set: &FieldSet, notes: &mut Vec<String>) -> Result<(Vec<String>, FieldSet), ApiError> {
    let names: Vec<String> = match &plan.fields {
        Some(f) => f.clone(),
        None => set.field_names().into_iter().map(|(n, _, _)| n).collect(),
    };
    if plan.fields.is_none() {
        return Ok((names, set.clone()));
    }
    let (picked, n) = fields::with_fields(set, &crate::scenes::functions(plan.case), &names).map_err(bad)?;
    notes.extend(n);
    Ok((names, picked))
}

/// The components a field is written with at a part's points, and the number of them.
fn components(kind: FieldKind) -> &'static [Component] {
    match kind {
        FieldKind::Scalar => &[Component::Magnitude],
        FieldKind::Vector => &[Component::X, Component::Y, Component::Z],
        FieldKind::Tensor => &[Component::Xx, Component::Xy, Component::Xz, Component::Yx, Component::Yy, Component::Yz, Component::Zx, Component::Zy, Component::Zz],
    }
}

/// A part's shape and the values of `fields` at its points, from `set`: a derived part of the
/// case, or a field scene's streamlines named "Scene/Displayer". Notes (an empty part, a field
/// it cannot give) go to `notes`.
pub fn part_data(case: &Case, set: &FieldSet, name: &str, fields: &[String], notes: &mut Vec<String>) -> Result<PolyData, String> {
    let functions = crate::scenes::functions(case);
    let ev = Evaluator::new(set, &functions);
    let geometry = crate::scenes::part_geometry(case);
    let defs = crate::scenes::derived_parts(case);
    let meshes = crate::scenes::part_meshes(case);
    let parts = Parts { defs: &defs, meshes: &meshes };
    let kinds: Vec<(String, FieldKind)> = fields.iter().filter_map(|f| ev.info(f).map(|i| (f.clone(), i.kind))).collect();
    let refs: Vec<FieldRef> = kinds.iter().flat_map(|(f, k)| components(*k).iter().map(|c| FieldRef::component(f.clone(), *c))).collect();
    let mut d = PolyData::default();
    // the per-component values of each field, gathered into arrays below
    let mut cols: Vec<Vec<f64>> = vec![];
    if let Some(def) = defs.iter().find(|p| p.name == name) {
        if let PartShape::Point { at } = def.shape {
            d.points.push(at);
            d.verts.push(0);
            for r in &refs {
                cols.push(vec![fluidcraft_post::probe::value_at(set, &ev, r, at)?]);
            }
            if fluidcraft_post::parts::locator(set).at(at).is_none() {
                notes.push(format!("the point \"{name}\" lies outside the flow"));
            }
        } else {
            // the part is made once per field component, as a scene colours it
            let mut first = true;
            let shape_field = def.field().cloned().or_else(|| refs.first().cloned()).or_else(|| set.field_names().first().map(|f| FieldRef::new(f.0.clone())));
            let mut todo: Vec<Option<&FieldRef>> = refs.iter().map(Some).collect();
            if todo.is_empty() {
                todo.push(None);
            }
            for r in todo {
                let f = r.cloned().or_else(|| shape_field.clone()).ok_or("the solution has no fields to make the part from")?;
                let (built, n) = part_values(set, &ev, &geometry, parts, name, &f)?;
                if first {
                    notes.extend(n.into_iter().map(|x| format!("{name}: {x}")));
                }
                let (positions, values) = match built {
                    Built::Surface(t, _) => {
                        if first {
                            d.triangles = t.prim.indices.as_chunks::<3>().0.to_vec();
                        }
                        (t.prim.positions, t.values)
                    }
                    Built::Lines(l) => {
                        if first {
                            d.lines = l.prim.strips.windows(2).map(|w| (w[0]..w[1]).collect()).filter(|l: &Vec<u32>| l.len() >= 2).collect();
                        }
                        (l.prim.positions, l.values)
                    }
                };
                if first {
                    d.points = positions.iter().map(|p| p.map(f64::from)).collect();
                } else if positions.len() != d.points.len() {
                    return Err(format!("\"{name}\" came out differently for {}", f.label()));
                }
                if r.is_some() {
                    cols.push(if values.len() == d.points.len() { values } else { vec![f64::NAN; d.points.len()] });
                }
                first = false;
            }
        }
    } else if let Some(disp) = streamline_displayer(case, name) {
        let t = fluidcraft_post::scene::streamlines(set, &ev, &geometry, parts, disp, &refs)?;
        notes.extend(t.notes.into_iter().map(|x| format!("{name}: {x}")));
        d.points = t.lines.positions.iter().map(|p| p.map(f64::from)).collect();
        d.lines = t.lines.strips.windows(2).map(|w| (w[0]..w[1]).collect()).filter(|l: &Vec<u32>| l.len() >= 2).collect();
        cols = t.values;
    } else {
        let mut names: Vec<String> = defs.iter().map(|p| p.name.clone()).collect();
        names.extend(streamline_names(case));
        return Err(if names.is_empty() {
            format!("there is no derived part \"{name}\": the case has none (derived_part.add makes one)")
        } else {
            format!("there is no derived part or streamline displayer \"{name}\"; there are {}", names.join(", "))
        });
    }
    // one array per field, its components side by side
    let mut k = 0;
    for (f, kind) in &kinds {
        let c = components(*kind).len();
        let n = d.points.len();
        let mut values = vec![f64::NAN; n * c];
        for j in 0..c {
            if let Some(col) = cols.get(k + j).filter(|v| v.len() == n) {
                for (i, v) in col.iter().enumerate() {
                    values[i * c + j] = *v;
                }
            }
        }
        k += c;
        d.point_data.push(PointArray { name: f.clone(), components: c, values });
    }
    if d.is_empty() {
        notes.push(format!("\"{name}\" is empty in this solution: nothing to draw"));
    }
    Ok(d)
}

/// The streamline displayers of the case's field scenes, as "Scene/Displayer".
pub fn streamline_names(case: &Case) -> Vec<String> {
    let mut v = vec![];
    for s in case.scenes.iter() {
        if let SceneKind::Field(f) = &s.kind {
            for d in &f.displayers {
                if matches!(d.shape, fluidcraft_case::scene::Shape::Streamlines { .. } | fluidcraft_case::scene::Shape::SurfaceStreamlines { .. }) {
                    v.push(format!("{}/{}", s.name, d.name));
                }
            }
        }
    }
    v
}

/// The streamline displayer "Scene/Displayer" names.
fn streamline_displayer<'a>(case: &'a Case, name: &str) -> Option<&'a fluidcraft_case::scene::Displayer> {
    case.scenes.iter().find_map(|s| {
        let rest = name.strip_prefix(s.name.as_str())?.strip_prefix('/')?;
        let SceneKind::Field(f) = &s.kind else { return None };
        let d = f.displayer(rest)?;
        matches!(d.shape, fluidcraft_case::scene::Shape::Streamlines { .. } | fluidcraft_case::scene::Shape::SurfaceStreamlines { .. }).then_some(d)
    })
}

/// A name as a file name: letters, digits and - kept, the rest _.
fn safe(name: &str) -> String {
    name.chars().map(|c| if c.is_alphanumeric() || c == '-' { c } else { '_' }).collect()
}

/// Write `d` as `<base>_<part>.vtp` (and `.stl` for a surface when the plan says so).
fn write_part(plan: &Plan, base: &Path, name: &str, d: &PolyData) -> Result<Value, ApiError> {
    let stem = base.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let vtp = base.with_file_name(format!("{stem}_{}.vtp", safe(name)));
    fields::write_vtp(&vtp, d).map_err(io)?;
    let mut j = json!({"name": name, "file": vtp, "points": d.points.len(), "triangles": d.triangles.len(), "lines": d.lines.len()});
    if plan.stl && !d.triangles.is_empty() {
        let stl = vtp.with_extension("stl");
        let tris: Vec<[[f64; 3]; 3]> = d.triangles.iter().map(|t| t.map(|i| d.points[i as usize])).collect();
        fluidcraft::stl::write_stl(&stl, &tris).map_err(|e| io(format!("{}: {e}", stl.display())))?;
        j["stl"] = json!(stl);
    }
    Ok(j)
}

/// What [`write_one`] wrote: the file to open, the fields in it and each part's file (with what
/// the reply says of it).
struct Written {
    file: PathBuf,
    names: Vec<String>,
    parts: Vec<(PathBuf, Value)>,
}

/// Write one solution: the flow field at `base` (its extension set by what is written) and the
/// plan's parts beside it.
fn write_one(plan: &Plan, set: &FieldSet, base: &Path, notes: &mut Vec<String>) -> Result<Written, ApiError> {
    let (names, picked) = select(plan, set, notes)?;
    let file = fields::write_vtk(&picked, base).map_err(io)?;
    let mut parts = vec![];
    for name in &plan.parts {
        let d = part_data(plan.case, set, name, &names, notes).map_err(bad)?;
        let j = write_part(plan, base, name, &d)?;
        let f = PathBuf::from(j["file"].as_str().unwrap_or_default());
        parts.push((f, j));
    }
    Ok(Written { file, names, parts })
}

pub fn export_vtk(s: &mut Session, p: ExportVtk) -> Result<Output, ApiError> {
    let path = crate::commands::resolve(s, &p.path);
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| io(format!("{}: {e}", d.display())))?;
    }
    if p.fields.as_ref().is_some_and(|f| f.is_empty()) {
        return Err(bad("fields is empty: name the fields to write, or leave it out for every field the solver saved"));
    }
    let plan = Plan { case: &s.case, fields: p.fields.clone(), parts: p.parts.clone().unwrap_or_default(), stl: p.stl.unwrap_or(false) };
    let mut notes = vec![];
    match source(s, &p)? {
        Source::Solver => {
            let r = s.run.as_ref().ok_or_else(|| state("no flow field: call run.start first"))?;
            // a lattice Boltzmann run writes a legacy VTK file, whatever the extension asked for
            let path = if r.spec.fv.is_none() { path.with_extension("vtk") } else { path };
            let w = r.export_vtk(path).map_err(io)?;
            Ok(json!({"wrote": w, "source": "the run in memory"}).into())
        }
        Source::One(what, set) => {
            let base = path.with_extension("");
            let w = write_one(&plan, &set, &base, &mut notes)?;
            let mut j = json!({"wrote": w.file, "source": what, "step": set.step, "time_s": set.time, "fields": w.names});
            if !w.parts.is_empty() {
                j["parts"] = Value::Array(w.parts.into_iter().map(|x| x.1).collect());
            }
            if !notes.is_empty() {
                j["notes"] = json!(notes);
            }
            Ok(j.into())
        }
        Source::Series(list) => {
            // the files go into a folder named after the collection, the .pvd next to it
            let stem = path.file_stem().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| "flow".into());
            let dir = path.with_extension("");
            std::fs::create_dir_all(&dir).map_err(|e| io(format!("{}: {e}", dir.display())))?;
            let mut entries = vec![];
            let mut steps = vec![];
            let mut names = vec![];
            for (i, st) in list.iter().enumerate() {
                let set = load(st, plan.case)?;
                let tag = st.step.map_or_else(|| format!("{i:04}"), |n| format!("{n:06}"));
                let base = dir.join(format!("{stem}_{tag}"));
                let w = write_one(&plan, &set, &base, &mut notes)?;
                names = w.names;
                entries.push(PvdEntry { time: set.time, part: 0, file: w.file.clone() });
                for (k, (f, _)) in w.parts.iter().enumerate() {
                    entries.push(PvdEntry { time: set.time, part: k + 1, file: f.clone() });
                }
                steps.push(json!({"step": st.step, "time_s": set.time, "file": w.file, "parts": w.parts.iter().map(|x| &x.0).collect::<Vec<_>>()}));
            }
            notes.sort();
            notes.dedup();
            let pvd = fields::write_pvd(&path, &entries).map_err(io)?;
            let mut j = json!({"wrote": pvd, "source": format!("every saved step of run {}", list[0].run.map_or("–".into(), |r| r.to_string())), "folder": dir, "steps": steps, "fields": names});
            if !plan.parts.is_empty() {
                j["parts"] = json!(plan.parts);
            }
            if !notes.is_empty() {
                j["notes"] = json!(notes);
            }
            Ok(j.into())
        }
    }
}
