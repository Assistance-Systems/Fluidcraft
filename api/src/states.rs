// SPDX-License-Identifier: AGPL-3.0-or-later
//! Saved states: every moment of a run that was saved to disk, listed and opened for looking
//! at, as STAR-CCM+ opens the simulation files a run writes every so many iterations.
//!
//! A saved state is one of
//!
//! - a post file (`post/<step>.fcpf`): every zone and field, what a run saves as its saved
//!   states setting says ([`fluidcraft_case::results::SaveFieldsSettings`]) and when it ends;
//! - a restart file (`restart/restart-<step>.fcck`): the whole solver state, saved to continue
//!   from. Its cell fields are opened with the mesh of the run (a post file's mesh file, or
//!   `mesh.vtu` next to the folder for a program such as the KCS example);
//! - a `.vtu` file a program wrote (`fields_005.00.vtu`, read as ParaView reads it).
//!
//! [`list`] finds them in any folder: a case's output folder (every run), one run's folder, or
//! the output folder of a program that writes `restart/` and `mesh.vtu` (the KCS example).
//! Listing and opening only read: a run that is still going is not disturbed, and the files it
//! writes appear whole or not at all (they are written to a temporary file and renamed).
//!
//! A post file keeps the reference values its snapshot had (density, speed, pressure, viscosity,
//! length and area, which the pressure and skin friction coefficients divide by). A restart file
//! and a `.vtu` file do not: they open with the reference values their run kept in its `run.json`,
//! and what that lacks comes from the case they are opened under ([`reference_for`]).

use fluidcraft::case::Case;
use fluidcraft_case::checkpoint::Reader;
use fluidcraft_case::field::CellType;
use fluidcraft_case::motion::Transform;
use fluidcraft_case::units::In;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use fluidcraft_post::data::next_revision;
use fluidcraft_post::{Field, FieldKind, FieldSet, Reference, Zone, ZoneMesh};
use serde::Serialize;
use std::collections::HashMap;
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock, Weak};

/// What a saved state's file holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum StateKind {
    /// Every zone and field (a post file): opens fast.
    Fields,
    /// The whole solver state, to continue from; its cell fields open too.
    Restart,
    /// A `.vtu` file of cell fields.
    Vtu,
}

impl StateKind {
    pub fn label(self) -> &'static str {
        match self {
            StateKind::Fields => "fields",
            StateKind::Restart => "restart",
            StateKind::Vtu => "VTU",
        }
    }
}

/// One saved moment.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SavedState {
    /// The run's number in its output folder (None in a program's folder).
    pub run: Option<u32>,
    /// Time step or iteration (None when the file does not say).
    pub step: Option<u64>,
    /// Physical time, s (steady runs: the iteration).
    pub time: f64,
    /// It is of a steady run, which has no time: its states are iterations.
    pub steady: bool,
    pub kind: StateKind,
    pub file: PathBuf,
    pub bytes: u64,
    /// When the file was written, ms since 1970.
    pub saved_ms: u64,
}

impl SavedState {
    /// When in its run it was saved: "step 400, t = 1.2500 s", or "iteration 400".
    pub fn moment(&self) -> String {
        match (self.step, self.steady) {
            (Some(n), true) => format!("iteration {n}"),
            (None, true) => format!("iteration {}", self.time.round()),
            (Some(n), false) => format!("step {n}, t = {:.4} s", self.time),
            (None, false) => format!("t = {:.4} s", self.time),
        }
    }

    /// Which run it is of and when it was saved: "run 3, iteration 400".
    pub fn of_run(&self) -> String {
        let run = self.run.map_or(String::new(), |r| format!("run {r}, "));
        format!("{run}{}", self.moment())
    }

    /// "run 3, step 400, t = 1.2500 s (fields)", for lists.
    pub fn describe(&self) -> String {
        format!("{} ({})", self.of_run(), self.kind.label())
    }

    /// Whether a run can continue from it (restart files; run.resume with `file`).
    pub fn can_continue(&self) -> bool {
        self.kind == StateKind::Restart
    }
}

/// A run found in a listed folder.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct RunEntry {
    pub run: u32,
    pub folder: PathBuf,
    /// "running", "finished", "stopped" or "failed".
    pub state: String,
    pub solver: String,
    pub time: f64,
    pub steps: u64,
}

/// What kind of folder was listed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum FolderKind {
    /// A case's output folder: `runs/<NNN>/`.
    Output,
    /// One run's folder (`run.json`).
    Run,
    /// A program's output folder: `restart/`, `post/` and `.vtu` files without a run manifest.
    Program,
}

/// The saved states of a folder, oldest first.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Listing {
    pub folder: PathBuf,
    pub kind: FolderKind,
    pub runs: Vec<RunEntry>,
    pub states: Vec<SavedState>,
    /// The mesh that restart files and `.vtu` time steps of a program's folder open with.
    pub mesh: Option<PathBuf>,
    /// The run meant where none is named ([`crate::Session::saved_states`] says which).
    #[serde(skip)]
    pub meant: Meant,
}

/// The run meant where none is named.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Meant {
    /// The folder's newest.
    #[default]
    Newest,
    /// This one, the case's own.
    Run(u32),
    /// None: the runs that saved a state are all of other cases, which write to the same folder.
    NotOne,
}

impl Listing {
    /// Run `run`, or without one the run that is meant then.
    pub fn run_of(&self, run: Option<u32>) -> Option<u32> {
        run.or(match self.meant {
            Meant::Newest => self.states.iter().filter_map(|s| s.run).max(),
            Meant::Run(n) => Some(n),
            Meant::NotOne => None,
        })
    }

    /// Whether any run in it is still going (or died without saying so).
    pub fn running(&self) -> bool {
        self.runs.iter().any(|r| r.state == "running")
    }
}

fn meta(p: &Path) -> (u64, u64) {
    let m = std::fs::metadata(p).ok();
    let ms = m
        .as_ref()
        .and_then(|m| m.modified().ok())
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map_or(0, |d| d.as_millis() as u64);
    (m.map_or(0, |m| m.len()), ms)
}

/// Every saved state in `folder`: a case's output folder, a run's folder or a program's output
/// folder. Only reads.
pub fn list(folder: &Path) -> Result<Listing, String> {
    if !folder.is_dir() {
        return Err(format!("{} is not a folder", folder.display()));
    }
    let runs = fluidcraft_case::results::list(folder);
    if !runs.is_empty() {
        let mut l = Listing { folder: folder.to_path_buf(), kind: FolderKind::Output, runs: vec![], states: vec![], mesh: None, meant: Meant::Newest };
        for (n, dir) in runs {
            add_run(&mut l, n, &dir);
        }
        return Ok(l);
    }
    if let Ok(m) = fluidcraft_case::results::read_manifest(folder) {
        let mut l = Listing { folder: folder.to_path_buf(), kind: FolderKind::Run, runs: vec![], states: vec![], mesh: None, meant: Meant::Newest };
        add_run(&mut l, m.run, folder);
        return Ok(l);
    }
    let mut l = Listing { folder: folder.to_path_buf(), kind: FolderKind::Program, runs: vec![], states: vec![], mesh: None, meant: Meant::Newest };
    // post files
    for p in files(&folder.join("post"), |n| n.ends_with(".fcpf")) {
        if let Ok(h) = fluidcraft_post::io::read_header(&p) {
            let (bytes, saved_ms) = meta(&p);
            l.states.push(SavedState { run: None, step: Some(h.step), time: h.time, steady: false, kind: StateKind::Fields, file: p, bytes, saved_ms });
        }
    }
    // restart files
    for p in files(&folder.join("restart"), |n| {
        n.starts_with("restart-") && n.ends_with(".fcck")
    }) {
        if let Some(s) = peek_restart(&p, None) {
            l.states.push(s);
        }
    }
    // .vtu time steps: every .vtu file but the mesh
    for p in files(folder, |n| n.ends_with(".vtu") && n != "mesh.vtu") {
        let (bytes, saved_ms) = meta(&p);
        let time = p.file_stem().and_then(|s| s.to_str()).and_then(|s| s.rsplit(['_', '-']).next()).and_then(|t| t.parse::<f64>().ok()).unwrap_or(0.0);
        l.states.push(SavedState { run: None, step: None, time, steady: false, kind: StateKind::Vtu, file: p, bytes, saved_ms });
    }
    l.mesh = [folder.join("mesh.vtu")].into_iter().find(|p| p.is_file());
    if l.states.is_empty() {
        return Err(format!(
            "{} holds no saved states: no runs (runs/), no post files (post/*.fcpf), no restart files (restart/*.fcck) and no .vtu files",
            folder.display()
        ));
    }
    sort(&mut l.states);
    Ok(l)
}

fn sort(states: &mut [SavedState]) {
    states.sort_by(|a, b| {
        a.run
            .cmp(&b.run)
            .then(a.time.total_cmp(&b.time))
            .then(a.step.cmp(&b.step))
            .then((a.kind as u8).cmp(&(b.kind as u8)))
    });
}

fn files(dir: &Path, keep: impl Fn(&str) -> bool) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.file_type().is_ok_and(|t| t.is_file()))
        .filter(|e| e.file_name().to_str().is_some_and(&keep))
        .map(|e| e.path())
        .collect();
    v.sort();
    v
}

fn add_run(l: &mut Listing, n: u32, dir: &Path) {
    let Ok(m) = fluidcraft_case::results::read_manifest(dir) else {
        return;
    };
    l.runs.push(RunEntry {
        run: n,
        folder: dir.to_path_buf(),
        state: m.state.clone(),
        solver: m.solver.clone(),
        time: m.time,
        steps: m.steps,
    });
    let steady = crate::fv::steady_of(&m.summary);
    for h in &m.post {
        let p = dir.join(&h.file);
        if p.is_file() {
            let (bytes, saved_ms) = meta(&p);
            l.states.push(SavedState { run: Some(n), step: Some(h.step), time: h.time, steady, kind: StateKind::Fields, file: p, bytes, saved_ms });
        }
    }
    for h in &m.restarts {
        let p = dir.join(&h.file);
        if p.is_file() {
            let (bytes, saved_ms) = meta(&p);
            l.states.push(SavedState { run: Some(n), step: Some(h.step), time: h.time, steady, kind: StateKind::Restart, file: p, bytes, saved_ms });
        }
    }
    sort(&mut l.states);
}

/// The step and time of a restart file from its first entries, without reading the rest (a
/// restart file of a large mesh is hundreds of megabytes).
fn peek_restart(path: &Path, run: Option<u32>) -> Option<SavedState> {
    let mut head = vec![0u8; 4096];
    let mut f = std::fs::File::open(path).ok()?;
    let n = f.read(&mut head).ok()?;
    head.truncate(n);
    if head.len() < 8 || &head[..4] != b"FCCK" {
        return None;
    }
    let mut p = 8;
    let (mut step, mut time, mut saved) = (None, None, None);
    while p + 2 <= head.len() && (step.is_none() || time.is_none() || saved.is_none()) {
        let nl = u16::from_le_bytes([head[p], head[p + 1]]) as usize;
        let name = std::str::from_utf8(head.get(p + 2..p + 2 + nl)?).ok()?;
        p += 2 + nl;
        let len = u64::from_le_bytes(head.get(p + 1..p + 9)?.try_into().ok()?) as usize;
        p += 9;
        let value = head.get(p..p + len);
        let word = value
            .filter(|v| v.len() == 8)
            .map(|v| <[u8; 8]>::try_from(v).unwrap());
        match name {
            "restart/step" => step = word.map(u64::from_le_bytes),
            "restart/time" => time = word.map(f64::from_le_bytes),
            "restart/saved_ms" => saved = word.map(u64::from_le_bytes),
            _ => {}
        }
        p += len;
    }
    let (bytes, modified) = meta(path);
    Some(SavedState { run, step: Some(step?), time: time?, steady: false, kind: StateKind::Restart, file: path.to_path_buf(), bytes, saved_ms: saved.unwrap_or(modified) })
}

// ---------------------------------------------------------------- opening

/// Where the reference values of an opened saved state come from ([`reference_for`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceFrom {
    /// The state's own: a post file keeps them, and a run keeps them for its restart files.
    Run,
    /// The case's, as a live snapshot of that case takes them: the state keeps none (a `.vtu`
    /// file of a program, a run from before they were kept).
    Case,
    /// Made up (air at 1 m/s, 1 m and 1 m²): the state keeps none and no case was given.
    MadeUp,
}

/// The reference values a saved state's fields are opened with, and where they come from.
///
/// A post file keeps its own. A restart file and a `.vtu` file take the ones their run kept in its
/// `run.json` (the folder holding the file, or the one above `restart/`): density, speed, area and
/// length, and the pressure and viscosity of runs that kept them. What the run lacks is the case's
/// (`case`: the case the state is opened under, as a live snapshot of it takes them), the whole of
/// it for a run that kept none (from before 0.10) or a program's file with no run. Without a case
/// either, [`Reference::default`]: made up, as [`ReferenceFrom::MadeUp`] says.
pub fn reference_for(state: &SavedState, case: Option<&Case>) -> (Reference, ReferenceFrom) {
    if state.kind == StateKind::Fields {
        return match fluidcraft_post::io::read_header(&state.file) {
            Ok(h) => (Reference::from(h.reference), ReferenceFrom::Run),
            Err(_) => made_up_or(case),
        };
    }
    match kept_by_run(state) {
        Some(k) => {
            let made_up = Reference::default();
            let (pressure, viscosity) = case
                .map(crate::fields::pressure_and_viscosity)
                .unzip();
            let r = Reference {
                density: k.density,
                speed: k.speed,
                pressure: k.pressure.or(pressure).unwrap_or(made_up.pressure),
                viscosity: k.viscosity.or(viscosity).unwrap_or(made_up.viscosity),
                length: k.length,
                area: k.area,
            };
            (r, ReferenceFrom::Run)
        }
        None => made_up_or(case),
    }
}

/// The case's reference values, or the made-up ones when there is no case (or it has none to give).
fn made_up_or(case: Option<&Case>) -> (Reference, ReferenceFrom) {
    match case.and_then(crate::fields::case_reference) {
        Some(r) => (r, ReferenceFrom::Case),
        None => (Reference::default(), ReferenceFrom::MadeUp),
    }
}

/// What a run folder kept as the reference values of the run a state belongs to: the manifest of
/// the folder holding the file, or of the one above it (`restart/`, `post/`).
fn kept_by_run(state: &SavedState) -> Option<fluidcraft_case::results::RunReference> {
    let dir = state.file.parent()?;
    let m = [Some(dir), dir.parent()]
        .into_iter()
        .flatten()
        .find_map(|d| fluidcraft_case::results::read_manifest(d).ok())?;
    m.reference
}

/// What to tell the user about the reference values a saved state opens with, when they are not
/// its run's own: they are the case's, or made up. One plain sentence; None when they are the run's.
pub fn reference_warning(state: &SavedState, case: Option<&Case>) -> Option<String> {
    // (a post file keeps its own: nothing to look up)
    if state.kind == StateKind::Fields {
        return None;
    }
    let (r, from) = reference_for(state, case);
    warning_of(&r, from)
}

fn warning_of(r: &Reference, from: ReferenceFrom) -> Option<String> {
    match from {
        ReferenceFrom::Run => None,
        ReferenceFrom::Case => Some(format!(
            "This saved state keeps no reference values, so its coefficients use the open case's: density {} kg/m³, speed {}, pressure {}.",
            r.density, In(r.speed, "m/s"), In(r.pressure, "Pa")
        )),
        ReferenceFrom::MadeUp => Some(format!(
            "This saved state keeps no reference values and no case gives any, so its coefficients use made-up ones: density {} kg/m³, speed {}, pressure {}, length {} and area {}.",
            r.density, In(r.speed, "m/s"), In(r.pressure, "Pa"), In(r.length, "m"), In(r.area, "m²")
        )),
    }
}

/// Read a saved state's fields. `case` is the case the state is opened under: it gives the
/// reference values (what the pressure coefficient and the like divide by) that the state's run
/// did not keep ([`reference_for`]). `note` gets what is being done, for the slow steps (a large
/// `.vtu` mesh is read once a session, then from a cache), and the sentence of
/// [`reference_warning`] when the reference values are not the run's own.
pub fn load(
    state: &SavedState,
    case: Option<&Case>,
    note: &dyn Fn(&str),
) -> Result<FieldSet, String> {
    let mut set = match state.kind {
        StateKind::Fields => crate::fields::read_post(&state.file)?,
        StateKind::Restart | StateKind::Vtu => {
            let (reference, from) = reference_for(state, case);
            if let Some(w) = warning_of(&reference, from) {
                note(&w);
            }
            if state.kind == StateKind::Restart {
                // the density is only known when the run or the case gave the reference
                let density = (from != ReferenceFrom::MadeUp).then_some(reference.density);
                load_restart(state, reference, density, note)?
            } else {
                load_vtu(state, reference, note)?
            }
        }
    };
    // these files do not say whether the run was steady: a steady run's time is its iteration
    if state.kind != StateKind::Fields {
        let in_time = case.is_some_and(|c| c.setup.regions.get(0).and_then(|r| c.setup.physics.by_name(&r.physics)).is_some_and(|p| p.time == fluidcraft_case::setup::Time::Transient));
        set.steady = !in_time && set.step > 0 && set.time == set.step as f64;
    }
    set.revision = next_revision();
    Ok(set)
}

/// The mesh a restart file's cell fields go on: the run's post mesh (a run folder) or a
/// `mesh.vtu` in the program's folder (the folder above `restart/`).
fn restart_mesh(
    state: &SavedState,
    cells: usize,
    note: &dyn Fn(&str),
) -> Result<Arc<PolyMesh>, String> {
    let dir = state
        .file
        .parent()
        .and_then(Path::parent)
        .ok_or("the restart file is not in a restart folder")?;
    // a run folder: the mesh file of its post files
    for p in files(&dir.join("post"), |n| {
        n.starts_with("mesh-") && n.ends_with(".fcpm")
    }) {
        if let Ok(m) = fluidcraft_post::io::read_mesh_file(&p) {
            if m.n_cells() == cells {
                return Ok(m);
            }
        }
    }
    let vtu = dir.join("mesh.vtu");
    if vtu.is_file() {
        let m = vtu_mesh(&vtu, note)?;
        if m.n_cells() != cells {
            return Err(format!(
                "{} has {} cells, the restart file {}",
                vtu.display(),
                m.n_cells(),
                cells
            ));
        }
        return Ok(m);
    }
    Err(format!(
        "no mesh to show {} on: a run's restart files open with the mesh of its saved fields (post/), a program's with mesh.vtu next to its restart folder",
        state.file.display()
    ))
}

/// The name, unit and kind a solver's saved field shows under, as the solver's own fields are
/// named in scenes; None for entries that are not cell fields to look at.
fn field_name(key: &str) -> Option<(&'static str, &'static str)> {
    let k = key.strip_prefix("turbulence.").unwrap_or(key);
    Some(match k {
        "alpha" => ("Water fraction", ""),
        "p_rgh" => ("Pressure without hydrostatics", "Pa"),
        "p" => ("Pressure", "Pa"),
        "rho" => ("Density", "kg/m³"),
        "T" | "temperature" => ("Temperature", "K"),
        "nut" => ("Turbulent viscosity", "m²/s"),
        "k" => ("Turbulent kinetic energy", "m²/s²"),
        "omega" => ("Specific dissipation rate", "1/s"),
        "epsilon" => ("Turbulent dissipation rate", "m²/s³"),
        "nu_tilde" | "nuTilda" | "nut_tilde" => ("Modified turbulent viscosity", "m²/s"),
        "gamma" => ("Intermittency", ""),
        _ => return None,
    })
}

/// `density`, kg/m³, turns the pressure a pressure-based solver keeps over the density (m²/s²)
/// into Pa; None where it is not known, and the pressure shows as the file has it. It is the
/// density of the run's reference, which is the fluid's material density: the solver's own, as
/// the live snapshot multiplies by, is the same unless the solver works the density out from
/// the temperature or the mixture, when the pressure here is off by their ratio (the file does
/// not say which density it used).
fn load_restart(
    state: &SavedState,
    reference: Reference,
    density: Option<f64>,
    note: &dyn Fn(&str),
) -> Result<FieldSet, String> {
    note(&format!("reading {}", state.file.display()));
    let data = std::fs::read(&state.file).map_err(|e| format!("{}: {e}", state.file.display()))?;
    let mut r = Reader::new(data).map_err(|e| format!("{}: {e}", state.file.display()))?;
    if r.str("run/solver").as_deref() == Ok("lbm") {
        return Err("a lattice Boltzmann restart file holds the lattice's distributions, not fields to show: open the run's saved fields instead".into());
    }
    let time = r.f64("restart/time").unwrap_or(state.time);
    let step = r.u64("restart/step").ok().or(state.step).unwrap_or(0);
    let kcs = r.has("kcs/case");
    let (zone, fields_in, points) = r.scope("flow", |r| -> Result<_, String> {
        let names = r.names();
        let cells = match r.u64("cells") {
            Ok(n) => n as usize,
            Err(_) => r
                .f64s("alpha")
                .or_else(|_| r.f64s("p"))
                .map_err(|_| "the restart file says nothing of its cells".to_string())?
                .len(),
        };
        let mut fields: Vec<Field> = vec![];
        let get = |k: &str| r.f64s(k).ok().filter(|v| v.len() == cells);
        if let (Some(u0), Some(u1), Some(u2)) = (get("u0"), get("u1"), get("u2")) {
            let v = (0..cells).flat_map(|c| [u0[c], u1[c], u2[c]]).collect();
            fields.push(Field::new("Velocity", "m/s", FieldKind::Vector, v));
        }
        let mut keys: Vec<&String> = names.iter().collect();
        keys.sort();
        // the pressure-based solver keeps its pressure over the density (m²/s²), and its snapshots
        // show it in Pa: so does the state, with the density of the run's reference
        let per_density = density.filter(|_| {
            names.iter().any(|n| n.as_str() == "p")
                && !names.iter().any(|n| n == "alpha" || n == "p_rgh")
        });
        for k in keys {
            let Some((name, unit)) = field_name(k) else {
                continue;
            };
            if fields.iter().any(|f| f.name == name) {
                continue;
            }
            if let Some(v) = get(k) {
                let v = match per_density {
                    Some(rho) if k == "p" => v.iter().map(|p| p * rho).collect(),
                    _ => v,
                };
                fields.push(Field::new(name, unit, FieldKind::Scalar, v));
            }
        }
        // the pressure and density of a free-surface run, as the solver gives them: p = p_rgh + ρ g·x
        let alpha = get("alpha");
        let phases = match (r.f64("rho.liquid"), r.f64("rho.gas"), r.f64s("gravity")) {
            (Ok(l), Ok(g), Ok(v)) if v.len() == 3 => Some((l, g, [v[0], v[1], v[2]])),
            // restart files of the KCS example from before they said so: its water and air
            _ if kcs => Some((999.5, 1.225, [0.0, 0.0, -9.80665])),
            _ => None,
        };
        let points = r.f64s("points").ok();
        Ok((cells, fields, (points, alpha, phases, get("p_rgh"))))
    })?;
    let (points, alpha, phases, p_rgh) = points;
    let cells = zone;
    let mut fields = fields_in;
    let base = restart_mesh(state, cells, note)?;
    let mesh = match points {
        Some(p) if p.len() == 3 * base.n_points() => {
            let mut m = (*base).clone();
            m.set_points(p.as_chunks::<3>().0.to_vec());
            Arc::new(m)
        }
        _ => base,
    };
    if let (Some(a), Some((rl, rg, g)), Some(prgh)) = (alpha, phases, p_rgh) {
        let rho: Vec<f64> = a
            .iter()
            .map(|a| a.clamp(0.0, 1.0) * rl + (1.0 - a.clamp(0.0, 1.0)) * rg)
            .collect();
        let p = mesh
            .cell_centres()
            .iter()
            .zip(&rho)
            .zip(&prgh)
            .map(|((x, r), p)| p + r * (g[0] * x[0] + g[1] * x[1] + g[2] * x[2]))
            .collect();
        fields.insert(
            fields
                .iter()
                .position(|f| f.name == "Pressure without hydrostatics")
                .unwrap_or(fields.len()),
            Field::new("Pressure", "Pa", FieldKind::Scalar, p),
        );
        if !fields.iter().any(|f| f.name == "Density") {
            fields.push(Field::new("Density", "kg/m³", FieldKind::Scalar, rho));
        }
    }
    let zone = Zone {
        name: "Fluid".into(),
        mesh: ZoneMesh::Poly(mesh),
        transform: Transform::default(),
        mask: Arc::new(vec![CellType::Active; cells]),
        fields,
    };
    Ok(FieldSet {
        zones: vec![zone],
        time,
        steady: false,
        step,
        reference,
        revision: 0,
        // a saved state keeps the flow's fields only, not the particles' tracks
        particles: None,
    })
}

fn load_vtu(
    state: &SavedState,
    reference: Reference,
    note: &dyn Fn(&str),
) -> Result<FieldSet, String> {
    // a time step of the mesh next to it reads without its cells
    let beside = state
        .file
        .parent()
        .map(|d| d.join("mesh.vtu"))
        .filter(|p| p.is_file());
    let known = beside.as_deref().map(|p| vtu_mesh(p, note)).transpose()?;
    note(&format!("reading {}", state.file.display()));
    let v = fluidcraft_mesh::vtk::read_vtu(&state.file, known.is_none())
        .map_err(|e| format!("{}: {e}", state.file.display()))?;
    let n = v
        .cell_data
        .first()
        .map(|a| a.values.len() / a.components.max(1));
    let mesh = match known {
        Some(m) if n.is_none_or(|n| n == m.n_cells()) && v.points.len() == m.n_points() => {
            if v.points.as_slice() == m.points() {
                m
            } else {
                let mut moved = (*m).clone();
                moved.set_points(v.points.clone());
                Arc::new(moved)
            }
        }
        Some(_) => {
            // another mesh after all: read this file's own cells
            let full = fluidcraft_mesh::vtk::read_vtu(&state.file, true)
                .map_err(|e| format!("{}: {e}", state.file.display()))?;
            Arc::new(mesh_from_vtu(full, note)?)
        }
        None => Arc::new(mesh_from_vtu(v.clone(), note)?),
    };
    let cells = mesh.n_cells();
    let mut fields = vec![];
    for a in v.cell_data {
        if a.values.len() != cells * a.components {
            continue;
        }
        let (name, unit, kind) = vtu_field(&a.name, a.components);
        match kind {
            Some(kind) => fields.push(Field::new(name, unit, kind, a.values)),
            None => continue,
        }
    }
    let zone = Zone {
        name: "Fluid".into(),
        mesh: ZoneMesh::Poly(mesh),
        transform: Transform::default(),
        mask: Arc::new(vec![CellType::Active; cells]),
        fields,
    };
    Ok(FieldSet {
        zones: vec![zone],
        time: state.time,
        steady: false,
        step: state.step.unwrap_or(0),
        reference,
        revision: 0,
        // a saved state keeps the flow's fields only, not the particles' tracks
        particles: None,
    })
}

/// OpenFOAM-style names in `.vtu` files (the KCS example writes `alpha.water`, `U`, `p`, `nut`)
/// as FluidCraft names them; other names stay.
fn vtu_field(name: &str, components: usize) -> (String, String, Option<FieldKind>) {
    let kind = match components {
        1 => Some(FieldKind::Scalar),
        3 => Some(FieldKind::Vector),
        9 => Some(FieldKind::Tensor),
        _ => None,
    };
    let (n, u) = match name {
        "alpha.water" | "alpha" => ("Water fraction", ""),
        "U" => ("Velocity", "m/s"),
        "p" => ("Pressure", "Pa"),
        "p_rgh" => ("Pressure without hydrostatics", "Pa"),
        "nut" => ("Turbulent viscosity", "m²/s"),
        "k" => ("Turbulent kinetic energy", "m²/s²"),
        "omega" => ("Specific dissipation rate", "1/s"),
        "rho" => ("Density", "kg/m³"),
        "T" => ("Temperature", "K"),
        other => (other, ""),
    };
    (n.to_string(), u.to_string(), kind)
}

/// A mesh from a `.vtu` file's cells. Boundary faces on the sides of the bounding box go to
/// `domain/x-`, `domain/x+`, … (as the automated sea and tunnel meshes name them); the rest to
/// `walls` (a hull, a part).
pub fn mesh_from_vtu(
    v: fluidcraft_mesh::vtk::Vtu,
    note: &dyn Fn(&str),
) -> Result<PolyMesh, String> {
    note(&format!("building the mesh of {} cells", v.cells.len()));
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for p in &v.points {
        for i in 0..3 {
            lo[i] = lo[i].min(p[i]);
            hi[i] = hi[i].max(p[i]);
        }
    }
    let tol = 1e-7 * (0..3).map(|i| hi[i] - lo[i]).fold(0.0, f64::max).max(1e-30);
    let names = [
        "domain/x-",
        "domain/x+",
        "domain/y-",
        "domain/y+",
        "domain/z-",
        "domain/z+",
    ];
    let mut specs: Vec<PatchSpec> = names
        .iter()
        .map(|n| PatchSpec::new(*n, PatchKind::Patch))
        .collect();
    specs.push(PatchSpec::new("walls", PatchKind::Wall));
    // gets the face's point numbers and the points themselves
    let classify = |_: &[usize], pts: &[[f64; 3]]| {
        for (k, n) in [(0usize, 0usize), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)]
            .iter()
            .enumerate()
        {
            let (axis, side) = *n;
            let at = if side == 0 { lo[axis] } else { hi[axis] };
            if pts.iter().all(|p| (p[axis] - at).abs() <= tol) {
                return k;
            }
        }
        6
    };
    build(v.points, &v.cells, &specs, classify)
        .map_err(|e| format!("the .vtu file's cells do not make a mesh: {e}"))
}

/// A `.vtu` mesh, read once per process and then once per change of the file: kept as a mesh
/// file in the cache folder, which reads in seconds where a large ASCII `.vtu` takes minutes.
pub fn vtu_mesh(path: &Path, note: &dyn Fn(&str)) -> Result<Arc<PolyMesh>, String> {
    type Cache = Mutex<HashMap<String, Weak<PolyMesh>>>;
    static CACHE: OnceLock<Cache> = OnceLock::new();
    let (bytes, ms) = meta(path);
    let full = path.canonicalize().unwrap_or_else(|_| path.to_path_buf());
    let key = format!("{}|{bytes}|{ms}", full.display());
    let cache = CACHE.get_or_init(Default::default);
    if let Some(m) = cache
        .lock()
        .ok()
        .and_then(|c| c.get(&key).and_then(Weak::upgrade))
    {
        return Ok(m);
    }
    let dir = cache_dir().join(format!("{:016x}", fnv(key.as_bytes())));
    let cached = files(&dir, |n| n.starts_with("mesh-") && n.ends_with(".fcpm"))
        .into_iter()
        .next();
    let m = match cached.map(|p| fluidcraft_post::io::read_mesh_file(&p)) {
        Some(Ok(m)) => m,
        _ => {
            note(&format!(
                "reading the mesh {} (once: it is kept in a faster form for next time)",
                path.display()
            ));
            let v = fluidcraft_mesh::vtk::read_vtu(path, true)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            let m = Arc::new(mesh_from_vtu(v, note)?);
            if let Err(e) = fluidcraft_post::io::write_mesh_file(&dir, &m) {
                eprintln!(
                    "fluidcraft: could not keep the mesh of {} in {}: {e}",
                    path.display(),
                    dir.display()
                );
            }
            m
        }
    };
    if let Ok(mut c) = cache.lock() {
        c.retain(|_, w| w.strong_count() > 0);
        c.insert(key, Arc::downgrade(&m));
    }
    Ok(m)
}

/// Where meshes read from `.vtu` files are kept: FLUIDCRAFT_CACHE, else the system's temporary folder.
fn cache_dir() -> PathBuf {
    std::env::var_os("FLUIDCRAFT_CACHE")
        .map(PathBuf::from)
        .unwrap_or_else(|| std::env::temp_dir().join("fluidcraft-cache"))
        .join("vtu-meshes")
}

fn fnv(b: &[u8]) -> u64 {
    b.iter().fold(0xcbf29ce484222325u64, |h, x| {
        (h ^ *x as u64).wrapping_mul(0x100000001b3)
    })
}

/// Find the state of `listing` a command or the GUI asks for: by file, else by run and step
/// (the latest when not given), preferring fields over a restart file of the same moment.
pub fn pick<'a>(
    listing: &'a Listing,
    run: Option<u32>,
    step: Option<u64>,
    file: Option<&Path>,
) -> Result<&'a SavedState, String> {
    if let Some(f) = file {
        let want = f.canonicalize().unwrap_or_else(|_| f.to_path_buf());
        return listing
            .states
            .iter()
            .find(|s| {
                s.file == f
                    || s.file.canonicalize().is_ok_and(|p| p == want)
                    || s.file.file_name() == Some(f.as_os_str())
            })
            .ok_or_else(|| {
                format!(
                    "{} is not a saved state in {}",
                    f.display(),
                    listing.folder.display()
                )
            });
    }
    let run = listing.run_of(run);
    let of_run: Vec<&SavedState> = listing.states.iter().filter(|s| s.run == run).collect();
    if of_run.is_empty() {
        return Err(match run {
            Some(r) => format!("run {r} has no saved states"),
            None if listing.meant == Meant::NotOne => {
                "no run of this case has saved states, only other cases' runs in the same folder: give run for one of those (results.states lists them)".into()
            }
            None => "there are no saved states".into(),
        });
    }
    let rank = |s: &SavedState| match s.kind {
        StateKind::Fields => 0,
        StateKind::Vtu => 1,
        StateKind::Restart => 2,
    };
    match step {
        Some(n) => of_run
            .into_iter()
            .filter(|s| s.step == Some(n))
            .min_by_key(|s| rank(s))
            .ok_or_else(|| {
                let steps: Vec<String> = listing
                    .states
                    .iter()
                    .filter(|s| s.run == run)
                    .filter_map(|s| s.step)
                    .map(|s| s.to_string())
                    .collect();
                format!(
                    "no saved state at step {n}; there are steps {}",
                    steps.join(", ")
                )
            }),
        None => {
            let last = of_run.iter().map(|s| s.time).fold(f64::MIN, f64::max);
            Ok(of_run
                .into_iter()
                .filter(|s| s.time == last)
                .min_by_key(|s| rank(s))
                .expect("one has the latest time"))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::results::{RunManifest, RunWriter};
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::vtk::{write_vtu, CellField};

    fn tmp(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("fluidcraft-states-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_state_is_told_by_its_step_and_time_or_by_its_iteration() {
        let at = |step, steady| SavedState { run: Some(3), step, time: 1.25, steady, kind: StateKind::Fields, file: PathBuf::from("a"), bytes: 1, saved_ms: 0 };
        assert_eq!(at(Some(400), false).moment(), "step 400, t = 1.2500 s");
        assert_eq!(at(None, false).moment(), "t = 1.2500 s");
        // a steady run's states are iterations: no time to quote
        assert_eq!(at(Some(400), true).moment(), "iteration 400");
        assert_eq!(at(None, true).moment(), "iteration 1");
        assert_eq!((at(Some(400), false).describe(), at(Some(400), true).describe()), ("run 3, step 400, t = 1.2500 s (fields)".into(), "run 3, iteration 400 (fields)".into()));
        // which it is, the run says
        let dir = tmp("steady");
        for (n, summary) in [(1, "Pressure-based solver; 128 cells; steady; warning: a coarse mesh"), (2, "Pressure-based solver; 128 cells; time step 1.000e0 s")] {
            let run = dir.join("runs").join(format!("{n:03}"));
            std::fs::create_dir_all(run.join("post")).unwrap();
            let mut m = RunManifest::new(n, "fv_rans");
            m.summary = summary.into();
            m.post = vec![fluidcraft_case::results::HistoryEntry { step: 5, time: 5.0, file: "post/000005.fcpf".into() }];
            std::fs::write(run.join("post/000005.fcpf"), b"x").unwrap();
            std::fs::write(run.join("run.json"), serde_json::to_string(&m).unwrap()).unwrap();
        }
        let told: Vec<String> = list(&dir).unwrap().states.iter().map(SavedState::describe).collect();
        assert_eq!(told, ["run 1, iteration 5 (fields)", "run 2, step 5, t = 5.0000 s (fields)"]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn mesh() -> PolyMesh {
        BlockMesh::new([4, 3, 2], [0.0; 3], [4.0, 3.0, 2.0])
            .build()
            .unwrap()
    }

    /// A restart file as a free-surface run writes it (the parts the fields come from).
    fn restart_file(path: &Path, step: u64, time: f64, n: usize, kcs: bool, phases: bool) {
        let mut w = fluidcraft_case::restart::writer(step, time);
        if kcs {
            w.str("kcs/case", "grid coarse");
        }
        w.scope("flow", |w| {
            w.u64("cells", n as u64);
            w.f64s(
                "alpha",
                &(0..n)
                    .map(|c| if c % 2 == 0 { 1.0 } else { 0.0 })
                    .collect::<Vec<_>>(),
            );
            w.f64s("alpha.boundary", &[1.0; 3]);
            w.f64s("p_rgh", &vec![100.0; n]);
            for i in 0..3 {
                w.f64s(&format!("u{i}"), &vec![i as f64; n]);
            }
            w.f64s("flux", &[0.0; 7]);
            w.f64s("turbulence.nut", &vec![1e-5; n]);
            if phases {
                w.f64("rho.liquid", 1000.0);
                w.f64("rho.gas", 1.0);
                w.f64s("gravity", &[0.0, 0.0, -10.0]);
            }
        });
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, w.finish()).unwrap();
    }

    #[test]
    fn a_programs_folder_lists_and_opens_restart_files_and_vtu_steps() {
        let d = tmp("program");
        let m = mesh();
        let n = m.n_cells();
        write_vtu(&d.join("mesh.vtu"), &m, &[]).unwrap();
        restart_file(
            &d.join("restart/restart-0000000020.fcck"),
            20,
            0.5,
            n,
            true,
            false,
        );
        restart_file(
            &d.join("restart/restart-0000000010.fcck"),
            10,
            0.25,
            n,
            false,
            true,
        );
        std::fs::write(
            d.join("restart/restart-0000000030.fcck.tmp"),
            b"half written",
        )
        .unwrap();
        let u: Vec<[f64; 3]> = vec![[1.0, 2.0, 3.0]; n];
        write_vtu(
            &d.join("fields_005.00.vtu"),
            &m,
            &[
                CellField::Vector("U", &u),
                CellField::Scalar("alpha.water", &vec![0.5; n]),
            ],
        )
        .unwrap();

        let l = list(&d).unwrap();
        assert_eq!(l.kind, FolderKind::Program);
        assert_eq!(l.mesh.as_deref(), Some(d.join("mesh.vtu").as_path()));
        let kinds: Vec<(StateKind, Option<u64>, f64)> =
            l.states.iter().map(|s| (s.kind, s.step, s.time)).collect();
        assert_eq!(
            kinds,
            vec![
                (StateKind::Restart, Some(10), 0.25),
                (StateKind::Restart, Some(20), 0.5),
                (StateKind::Vtu, None, 5.0)
            ],
            "the half-written file is left out"
        );
        assert!(l.states[0].can_continue() && !l.states[2].can_continue());

        std::env::set_var("FLUIDCRAFT_CACHE", d.join("cache"));
        let quiet = |_: &str| {};
        // with densities and gravity in the file: p = p_rgh + ρ g·x
        let s = load(&l.states[0], None, &quiet).unwrap();
        assert_eq!((s.step, s.time), (10, 0.25));
        let z = &s.zones[0];
        assert_eq!(z.n_cells(), n);
        let names: Vec<&str> = z.fields.iter().map(|f| f.name.as_str()).collect();
        assert_eq!(
            names,
            [
                "Velocity",
                "Water fraction",
                "Pressure",
                "Pressure without hydrostatics",
                "Turbulent viscosity",
                "Density"
            ]
        );
        let ZoneMesh::Poly(pm) = &z.mesh else {
            panic!("a polyhedral zone")
        };
        let c = pm.cell_centres()[0];
        assert!(
            (z.field("Pressure").unwrap().values[0] - (100.0 - 1000.0 * 10.0 * c[2])).abs() < 1e-9
        );
        assert_eq!(z.field("Velocity").unwrap().values[..3], [0.0, 1.0, 2.0]);
        assert_eq!(
            pm.patches()
                .iter()
                .map(|p| (p.name.as_str(), p.len))
                .collect::<Vec<_>>()[..2],
            [("domain/x-", 6), ("domain/x+", 6)]
        );
        // KCS restart files from before they said so: its water and air
        let s = load(&l.states[1], None, &quiet).unwrap();
        assert!((s.zones[0].field("Density").unwrap().values[0] - 999.5).abs() < 1e-12);
        // the mesh was kept in the cache folder
        assert_eq!(
            files(&d.join("cache/vtu-meshes"), |_| true).len(),
            0,
            "only folders at the top"
        );
        assert!(
            std::fs::read_dir(d.join("cache/vtu-meshes"))
                .unwrap()
                .count()
                == 1
        );
        // a .vtu time step of the same mesh
        let s = load(&l.states[2], None, &quiet).unwrap();
        assert_eq!(s.time, 5.0);
        let f: Vec<&str> = s.zones[0].fields.iter().map(|f| f.name.as_str()).collect();
        assert_eq!(f, ["Velocity", "Water fraction"]);
        // picking
        assert_eq!(pick(&l, None, None, None).unwrap().kind, StateKind::Vtu);
        assert_eq!(pick(&l, None, Some(20), None).unwrap().time, 0.5);
        assert!(pick(&l, None, Some(99), None)
            .unwrap_err()
            .contains("10, 20"));
        assert_eq!(
            pick(&l, None, None, Some(Path::new("restart-0000000010.fcck")))
                .unwrap()
                .step,
            Some(10)
        );
        std::env::remove_var("FLUIDCRAFT_CACHE");
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// The particles a run saves beside its fields come back with the state, which is what
    /// `scene.animate` draws.
    #[test]
    fn a_saved_state_keeps_the_runs_particles() {
        let d = tmp("particles");
        let m = Arc::new(mesh());
        let n = m.n_cells();
        let mut w = RunWriter::create(&d, RunManifest::new(0, "fv_rans"), "").unwrap();
        let particles = Arc::new(fluidcraft_case::particles::ParticleResults {
            time: 0.1,
            injectors: vec!["Jet".into()],
            ..Default::default()
        });
        let set = FieldSet {
            zones: vec![Zone {
                name: "Fluid".into(),
                mesh: ZoneMesh::Poly(m),
                transform: Transform::default(),
                mask: Arc::new(vec![CellType::Active; n]),
                fields: vec![],
            }],
            time: 0.1,
            step: 5,
            particles: Some(particles.clone()),
            ..Default::default()
        };
        crate::fields::save_post(&mut w, &set, 0, &|_| {});
        let l = list(&d).unwrap();
        let s = load(&l.states[0], None, &|_| {}).unwrap();
        assert_eq!(s.particles, Some(particles));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn an_output_folder_lists_every_runs_fields_and_restart_files() {
        let d = tmp("output");
        let m = Arc::new(mesh());
        let n = m.n_cells();
        let mut w = RunWriter::create(&d, RunManifest::new(0, "fv_rans"), "").unwrap();
        for (step, t) in [(5u64, 0.1), (10, 0.2), (15, 0.3)] {
            let set = FieldSet {
                zones: vec![Zone {
                    name: "Fluid".into(),
                    mesh: ZoneMesh::Poly(m.clone()),
                    transform: Transform::default(),
                    mask: Arc::new(vec![CellType::Active; n]),
                    fields: vec![Field::new("Pressure", "Pa", FieldKind::Scalar, vec![t; n])],
                }],
                time: t,
                step,
                ..Default::default()
            };
            crate::fields::save_post(&mut w, &set, 2, &|_| {});
        }
        let mut r = fluidcraft_case::restart::writer(15, 0.3);
        r.scope("flow", |w| {
            w.u64("cells", n as u64);
            w.f64s("p", &vec![7.0; n]);
        });
        w.save_restart(15, 0.3, r, 2).unwrap();

        let l = list(&d).unwrap();
        assert_eq!(l.kind, FolderKind::Output);
        assert!(l.running(), "the run has not said it ended");
        let got: Vec<(Option<u32>, Option<u64>, StateKind)> =
            l.states.iter().map(|s| (s.run, s.step, s.kind)).collect();
        assert_eq!(
            got,
            vec![
                (Some(1), Some(10), StateKind::Fields),
                (Some(1), Some(15), StateKind::Fields),
                (Some(1), Some(15), StateKind::Restart)
            ],
            "keeping the newest 2 post files"
        );
        assert!(!d.join("runs/001/post/000005.fcpf").exists());
        // the latest moment opens from its fields, not from the restart file
        let s = pick(&l, None, None, None).unwrap();
        assert_eq!(s.kind, StateKind::Fields);
        assert_eq!(
            load(s, None, &|_| {}).unwrap().zones[0]
                .field("Pressure")
                .unwrap()
                .values[0],
            0.3f32 as f64,
            "saved in single precision"
        );
        // a run's restart file opens on the mesh of its saved fields
        let r = load(&l.states[2], None, &|_| {}).unwrap();
        assert_eq!(r.zones[0].field("Pressure").unwrap().values[0], 7.0);
        // one run's folder lists the same
        let one = list(&d.join("runs/001")).unwrap();
        assert_eq!((one.kind, one.states.len()), (FolderKind::Run, 3));
        assert!(list(&d.join("runs")).is_err());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
