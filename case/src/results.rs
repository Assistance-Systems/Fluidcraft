// SPDX-License-Identifier: AGPL-3.0-or-later
//! The result format: what a run leaves on disk, the same for every solver.
//!
//! Each run gets its own folder `<output>/runs/<NNN>/`:
//!
//! - `run.json`: the [`RunManifest`]: what ran, on what, how it ended, the report columns and
//!   the solution history (which saved states exist, at which times).
//! - `case.fluidcraft.toml`: the case exactly as it was run, so a result can always be traced
//!   back to (and re-run from) its settings.
//! - `samples.csv`: one line per sample: `step,time,<column>…` with the units in the header.
//! - `reports.csv` and `reports.json`: the values of the reports computed on boundaries and
//!   derived parts (surface statistics, pressure drops), a column per report named after it,
//!   `step,time [s],<report> [<unit>]…`, a line per sample; `reports.json` holds the reports'
//!   definitions, column by column. Reports added while the run goes add columns from their
//!   first sample on (the file is then written again; the earlier samples have none). Read
//!   with [`read_reports`].
//! - `fields/<step>.fcck`: saved solver states ([`crate::checkpoint`] format), the solution
//!   history. The last one also restarts the run.
//! - `restart/restart-<step>.fcck`: restart files ([`crate::restart`]): the whole state, saved
//!   every so often while the run goes (autosave) and when it ends, the newest few kept, so the
//!   run can be continued after a crash or for longer. Listed in the manifest's `restarts`.
//! - `post/<step>.fcpf`: every zone and field at the same moments, for looking at the flow
//!   after the run (`fluidcraft_post::io` format, solver-neutral), with the polyhedral meshes
//!   they share in `post/mesh-<hash>.fcpm`.
//! - `post/<step>.boundaries.fcck`: what the flow a run ended with has on its boundaries
//!   ([`crate::boundary_values`]), for the reports that are made after it.
//! - `body.csv`: when the run moves a free body, its motion after every time step: time, then
//!   the [`RigidBodyState`] ([`BODY_COLUMNS`], world frame).
//! - `panels.json` and `panels.csv`: when the case has hull pressure panels, the panels (their
//!   boxes in the body's geometry coordinates, the mesh faces in each and their area,
//!   [`PanelLayout`]) and after every time step each panel's area-averaged pressure and its
//!   wetted area (the faces whose cells are at least half water). Read with [`read_panels`].
//! - `residuals.csv`: the residuals of every iteration (a run in time: every time step) the
//!   solver measured them, so the residual plot shows them again after the case is reopened:
//!   `step,time [s]`, a column per equation as the solver scales it, then the same columns over
//!   their largest of the run's first 5 measurements (`<equation> (first 5)`) and not normalised
//!   (`<equation> (off)`). Read with [`read_residuals`].
//! - `checks.json`: what the checks go by of a run that has ended (how far its residuals fell, how
//!   much its reports still move, its y+), written by the session that ran it, so that a case
//!   opened again is judged by its run and not as one that has not run.
//! - `read_since.json`: values of reports that came after the run, read from the flow it ended with
//!   when they were asked for. Written by the program that read them, for its own version.
//!
//! A run that is still going (or that crashed) has `finished_ms: null` and `state: "running"`.
//!
//! `<output>/runs/along.json` lists runs that go with a case file they were not started from, such
//! as those made before the case was saved for the first time ([`Along`]).

use crate::motion::RigidBodyState;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

pub const RESULT_FORMAT: u32 = 1;

/// The columns of `body.csv` after `time [s]`: the body's [`RigidBodyState`], world frame. The
/// acceleration is the CG's (gravity's pull included, as d²x/dt²), not what an accelerometer reads.
pub const BODY_COLUMNS: [&str; 19] = [
    "x [m]",
    "y [m]",
    "z [m]",
    "qw",
    "qx",
    "qy",
    "qz",
    "vx [m/s]",
    "vy [m/s]",
    "vz [m/s]",
    "wx [rad/s]",
    "wy [rad/s]",
    "wz [rad/s]",
    "ax [m/s2]",
    "ay [m/s2]",
    "az [m/s2]",
    "alpha_x [rad/s2]",
    "alpha_y [rad/s2]",
    "alpha_z [rad/s2]",
];

/// One column of `samples.csv` after `step` and `time`.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Column {
    pub name: String,
    pub unit: String,
}

/// A saved state of the solution.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct HistoryEntry {
    pub step: u64,
    /// Physical time, s.
    pub time: f64,
    /// Path relative to the run folder, e.g. "fields/000400.fcck".
    pub file: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RunManifest {
    pub format: u32,
    /// The run's number in its output folder, from 1.
    pub run: u32,
    pub fluidcraft_version: String,
    /// The case file the run was started from (None for a case never saved).
    pub case_file: Option<PathBuf>,
    /// "lbm", "fv_rans" or "fv_density", as the case names its method.
    pub solver: String,
    pub device: String,
    /// Grid size, time step and the like, in one line.
    pub summary: String,
    pub started_ms: u64,
    pub finished_ms: Option<u64>,
    /// "running", "finished", "stopped" or "failed".
    pub state: String,
    pub reason: Option<String>,
    pub steps: u64,
    /// Physical time reached, s.
    pub time: f64,
    pub columns: Vec<Column>,
    pub history: Vec<HistoryEntry>,
    /// Saved post files (every zone and field), e.g. "post/000400.fcpf": what scenes and
    /// exports read after the run. Runs written before post files existed have none.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub post: Vec<HistoryEntry>,
    /// Restart files kept, e.g. "restart/restart-0000000400.fcck", oldest first.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub restarts: Vec<HistoryEntry>,
    /// The restart file this run continued from (a path), when it is the continuation of
    /// another run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resumed_from: Option<String>,
    /// Its samples and residuals begin with those of the run it continued, back to where the flow began: it is as one run
    /// that was made in one go. (Not when the set-up was changed in between.)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub whole: bool,
    /// The reference values the run's coefficients divide by. Runs from before 0.10 have none:
    /// their reference area is recovered from the Fx and Cd columns.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<RunReference>,
    /// Pictures the scenes saved as the run went ("Save a picture every"), oldest first.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pictures: Vec<PictureEntry>,
    /// The digest of the part as the run took it: runs with the same one had parts of the same
    /// shape, whatever their files are called. None without a part, and for runs from before it
    /// was kept.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shape: Option<String>,
    /// The digests of what else the run read from files, each by what it is to the case ("Mesh \"wing.msh\"", "Table \"Ramp\""):
    /// a file can hold something else later under the same name. Empty for a run that read none, and for runs from before it
    /// was kept.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub files: BTreeMap<String, String>,
    /// What a parameter study gave this run in place of the case's own: "Inlet speed 12 m/s". None
    /// for a run of the case as it was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub variant: Option<String>,
    /// Where the flow the run ended with is wrong: it holds more energy there than it can.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy_spot: Option<crate::solver::EnergySpot>,
}

/// A picture a scene saved during a run ([`RunManifest::pictures`]).
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PictureEntry {
    /// The scene's name.
    pub scene: String,
    pub step: u64,
    /// Physical time, s.
    pub time: f64,
    /// Path relative to the run folder, e.g. "pictures/Mid plane/000400.png".
    pub file: String,
}

/// The reference values a run's coefficients divide by ([`RunManifest::reference`]).
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RunReference {
    /// Reference density, kg/m³.
    pub density: f64,
    /// Reference speed, m/s.
    pub speed: f64,
    /// Reference area: the part's frontal area along X (a 2D section's chord × thickness), m².
    pub area: f64,
    /// Reference length: the part's larger extent along Y or Z (a 2D section's chord), m.
    pub length: f64,
    /// The pressure the pressure coefficients are measured from: the gauge pressure of the
    /// undisturbed stream, Pa. Runs from before it was kept have none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure: Option<f64>,
    /// The fluid's kinematic viscosity, m²/s. Runs from before it was kept have none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity: Option<f64>,
    /// Values of the reports that need no run (frontal areas, m²), by report name.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub reports: std::collections::BTreeMap<String, f64>,
}

impl RunManifest {
    pub fn new(run: u32, solver: &str) -> RunManifest {
        RunManifest {
            format: RESULT_FORMAT,
            run,
            fluidcraft_version: String::new(),
            case_file: None,
            solver: solver.into(),
            device: String::new(),
            summary: String::new(),
            started_ms: now_ms(),
            finished_ms: None,
            state: "running".into(),
            reason: None,
            steps: 0,
            time: 0.0,
            columns: vec![],
            history: vec![],
            post: vec![],
            restarts: vec![],
            resumed_from: None,
            whole: false,
            reference: None,
            pictures: vec![],
            shape: None,
            files: BTreeMap::new(),
            variant: None,
            energy_spot: None,
        }
    }

    /// The latest saved state (to restart from or to look at).
    pub fn latest(&self) -> Option<&HistoryEntry> {
        self.history.iter().max_by_key(|h| h.step)
    }

    /// The saved state nearest to time `t`.
    pub fn nearest(&self, t: f64) -> Option<&HistoryEntry> {
        self.history.iter().min_by(|a, b| (a.time - t).abs().total_cmp(&(b.time - t).abs()))
    }

    /// The post file of time step `step`, or the latest one when `step` is None.
    pub fn post_file(&self, step: Option<u64>) -> Option<&HistoryEntry> {
        match step {
            Some(s) => self.post.iter().find(|h| h.step == s),
            None => self.post.iter().max_by_key(|h| h.step),
        }
    }
}

/// What the interval of [`SaveFieldsSettings`] counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum SaveUnit {
    /// Time steps (transient) or iterations (steady).
    Steps,
    /// Seconds of simulated (physical) time.
    SimSeconds,
    /// Minutes of wall-clock time.
    #[default]
    WallMinutes,
}

impl SaveUnit {
    pub const ALL: [SaveUnit; 3] = [SaveUnit::Steps, SaveUnit::SimSeconds, SaveUnit::WallMinutes];

    /// In words, for the GUI ("steps", "s simulated", "min").
    pub fn label(self) -> &'static str {
        match self {
            SaveUnit::Steps => "steps",
            SaveUnit::SimSeconds => "s simulated",
            SaveUnit::WallMinutes => "min wall-clock",
        }
    }
}

/// Saved states ("Solution history"; STAR-CCM+: auto save of simulation files and solution
/// history): how often a run saves every zone and field as a post file (`post/<step>.fcpf`),
/// so each moment can be opened and looked at later, also while the run still goes. A run
/// always saves its last state as well.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SaveFieldsSettings {
    /// Save every this many `unit`s (0: only the last state).
    pub every: f64,
    pub unit: SaveUnit,
    /// Keep the newest this many saved states of each run (0: keep them all).
    #[serde(default)]
    pub keep: usize,
}

impl Default for SaveFieldsSettings {
    /// Every 10 minutes of wall-clock time, keeping the newest 10: a long run can be looked at
    /// as it goes, and a run of days does not fill the disk.
    fn default() -> Self {
        SaveFieldsSettings { every: 10.0, unit: SaveUnit::WallMinutes, keep: 10 }
    }
}

impl SaveFieldsSettings {
    /// Only the last state.
    pub const OFF: SaveFieldsSettings = SaveFieldsSettings { every: 0.0, unit: SaveUnit::WallMinutes, keep: 0 };

    /// Every `s` seconds of simulated time, keeping all (run.start's `history_every_s`).
    pub fn sim_seconds(s: f64) -> SaveFieldsSettings {
        SaveFieldsSettings { every: s, unit: SaveUnit::SimSeconds, keep: 0 }
    }

    pub fn enabled(&self) -> bool {
        self.every > 0.0 && self.every.is_finite()
    }

    /// In words, for logs and the GUI.
    pub fn describe(&self) -> String {
        if !self.enabled() {
            return "only the last state".into();
        }
        let n = if self.every == self.every.round() { format!("{:.0}", self.every) } else { format!("{}", self.every) };
        let keep = if self.keep == 0 { "keeping all".to_string() } else { format!("keeping the newest {}", self.keep) };
        format!("every {n} {}, {keep}", self.unit.label())
    }
}

/// When the next saved state is due, counted from the last one.
pub struct FieldSaves {
    pub settings: SaveFieldsSettings,
    last_step: u64,
    last_time: f64,
    last_wall: std::time::Instant,
}

impl FieldSaves {
    /// Count from now, from `step` and from physical time `time` (where the run starts or continues).
    pub fn new(settings: SaveFieldsSettings, step: u64, time: f64) -> FieldSaves {
        FieldSaves { settings, last_step: step, last_time: time, last_wall: std::time::Instant::now() }
    }

    /// Whether a save is due after `step`, at physical time `time`.
    pub fn due(&self, step: u64, time: f64) -> bool {
        let s = &self.settings;
        if !s.enabled() {
            return false;
        }
        match s.unit {
            SaveUnit::Steps => step >= self.last_step + (s.every.round() as u64).max(1),
            SaveUnit::SimSeconds => time >= self.mark(),
            SaveUnit::WallMinutes => self.last_wall.elapsed().as_secs_f64() >= s.every * 60.0,
        }
    }

    /// How many steps of `dt` it is from `step`, at physical time `time`, to the one after which the
    /// next save is due. `None` when the clock on the wall decides, or nothing is saved.
    pub fn due_in(&self, step: u64, time: f64, dt: f64) -> Option<u64> {
        let s = &self.settings;
        if !s.enabled() {
            return None;
        }
        match s.unit {
            SaveUnit::Steps => Some((self.last_step + (s.every.round() as u64).max(1)).saturating_sub(step).max(1)),
            SaveUnit::SimSeconds => Some(((self.mark() - time) / dt).ceil().max(1.0) as u64),
            SaveUnit::WallMinutes => None,
        }
    }

    /// The physical time from which the next save is due: a little early, so that a step that lands a
    /// hair short of a whole interval still counts.
    fn mark(&self) -> f64 {
        self.last_time + self.settings.every - 1e-9 * self.settings.every.max(1.0)
    }

    /// A state was saved after `step`, at `time`. Physical time counts in whole intervals, so
    /// saves stay on the marks (0.1, 0.2, …) whatever the time step.
    pub fn saved(&mut self, step: u64, time: f64) {
        let s = &self.settings;
        self.last_step = step;
        self.last_time = if s.unit == SaveUnit::SimSeconds && s.enabled() { (time / s.every + 1e-9).floor() * s.every } else { time };
        self.last_wall = std::time::Instant::now();
    }
}

pub fn now_ms() -> u64 {
    std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(0)
}

/// The folder that holds an output folder's runs.
pub fn runs_dir(output: &Path) -> PathBuf {
    output.join("runs")
}

/// The run folders of an output folder, by number: those in it, and those somewhere else that go
/// with a case that writes here ([`Along`]).
pub fn list(output: &Path) -> Vec<(u32, PathBuf)> {
    let mut v: Vec<(u32, PathBuf)> = std::fs::read_dir(runs_dir(output))
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| Some((e.file_name().to_str()?.parse::<u32>().ok()?, e.path())))
        .collect();
    for (n, dir) in along(output).into_iter().filter_map(|a| Some((a.run, a.folder?))) {
        // (two cases can have the same one)
        if v.iter().all(|(m, d)| *m != n && *d != dir) {
            v.push((n, dir));
        }
    }
    v.retain(|(_, p)| p.join("run.json").exists());
    v.sort_by_key(|(n, _)| *n);
    v
}

/// A run that goes with a case file it was not started from: made before the case was saved for
/// the first time, or saved as this file. It stays where it was written, and the output folder of
/// the case lists it (`runs/along.json`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Along {
    /// Its number in this output folder.
    pub run: u32,
    /// Where it is; None when it is in this output folder.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub folder: Option<PathBuf>,
    /// The name of the case file it goes with.
    pub case: String,
}

const ALONG: &str = "along.json";

/// The runs in `output` that go with a case file they were not started from.
pub fn along(output: &Path) -> Vec<Along> {
    std::fs::read_to_string(runs_dir(output).join(ALONG)).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default()
}

/// Have the runs in the folders `runs` go with the case file called `case`, which writes its
/// results to `output`: that folder lists them from now on, under their own numbers where those are
/// free. Nothing is moved or copied, so a run that still goes is not disturbed.
pub fn go_along(output: &Path, case: &str, runs: &[PathBuf]) -> std::io::Result<()> {
    let here = runs_dir(output);
    let (mut all, mut listed) = (along(output), list(output));
    let before = all.len();
    for dir in runs {
        let free = |n: &u32| listed.iter().all(|l| l.0 != *n);
        let known = listed.iter().find(|l| l.1 == *dir).map(|l| l.0);
        let own = || dir.file_name()?.to_str()?.parse::<u32>().ok().filter(free);
        let run = known.or_else(own).unwrap_or_else(|| listed.iter().map(|l| l.0).max().unwrap_or(0) + 1);
        let a = Along { run, folder: (dir.parent() != Some(here.as_path())).then(|| dir.clone()), case: case.into() };
        if !all.contains(&a) {
            all.push(a);
        }
        listed.push((run, dir.clone()));
    }
    if all.len() == before {
        return Ok(());
    }
    std::fs::create_dir_all(&here)?;
    write_whole(&here.join(ALONG), &all)
}

/// Write `what` in the file `path`, whole or not at all for a reader that looks in while it is written. Studio reads such
/// files many times a second, and Windows does not replace a file that somebody has open: it is tried again then.
fn write_whole(path: &Path, what: &impl Serialize) -> std::io::Result<()> {
    crate::restart::write_atomic(path, &serde_json::to_vec_pretty(what).unwrap_or_default())
}

pub fn read_manifest(dir: &Path) -> std::io::Result<RunManifest> {
    let t = std::fs::read_to_string(dir.join("run.json"))?;
    serde_json::from_str(&t).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
}

fn write_manifest(dir: &Path, m: &RunManifest) -> std::io::Result<()> {
    write_whole(&dir.join("run.json"), m)
}

/// The run in `dir`, a variant of a study, has the set-up its case was given since: it is an
/// ordinary run of the case from now on.
pub fn no_variant(dir: &Path) -> std::io::Result<()> {
    let mut m = read_manifest(dir)?;
    match m.variant.take() {
        // (a run that goes writes its manifest again when it ends)
        Some(_) if m.state != "running" => write_manifest(dir, &m),
        _ => Ok(()),
    }
}

/// The run in `dir` ended without its writer ([`RunWriter::finish`]), by a fault of the program: a
/// manifest that still says the run goes says that it failed, and why.
pub fn end_failed(dir: &Path, reason: &str) -> std::io::Result<()> {
    let mut m = read_manifest(dir)?;
    if m.state != "running" {
        return Ok(());
    }
    (m.state, m.reason, m.finished_ms) = ("failed".into(), Some(reason.into()), Some(now_ms()));
    write_manifest(dir, &m)
}

/// The samples of a run: the header's columns and the rows (step, time, columns…).
pub fn read_samples(dir: &Path) -> std::io::Result<(Vec<String>, Vec<Vec<f64>>)> {
    let t = std::fs::read_to_string(dir.join("samples.csv"))?;
    let mut lines = t.lines();
    let header = header_cells(lines.next().unwrap_or_default());
    let rows = lines.filter(|l| !l.trim().is_empty()).map(|l| l.split(',').map(|x| x.trim().parse().unwrap_or(f64::NAN)).collect()).collect();
    Ok((header, rows))
}

/// A line of `reports.csv`: a value that is not a number is left empty.
fn report_line(step: u64, time: f64, values: &[f64]) -> String {
    let mut line = format!("{step},{time:e}");
    for v in values {
        if v.is_finite() {
            line.push_str(&format!(",{v:e}"));
        } else {
            line.push(',');
        }
    }
    line
}

/// What [`read_reports`] gives: each column's definition, the header, the rows.
pub type ReportValues = (Vec<serde_json::Value>, Vec<String>, Vec<Vec<f64>>);

/// The values of the reports computed on boundaries and derived parts that a run kept
/// (`reports.csv`): each column's definition from `reports.json` (as the run wrote it, null when
/// it is missing) and header, and the rows (step, time, a value per column; NaN where a sample
/// has none). Empty for a run that kept none.
pub fn read_reports(dir: &Path) -> std::io::Result<ReportValues> {
    let t = match std::fs::read_to_string(dir.join("reports.csv")) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok((vec![], vec![], vec![])),
        Err(e) => return Err(e),
    };
    let mut lines = t.lines();
    let header = header_cells(lines.next().unwrap_or_default());
    let rows = lines.filter(|l| !l.trim().is_empty()).map(|l| l.split(',').map(|x| x.trim().parse().unwrap_or(f64::NAN)).collect()).collect();
    let defs: Vec<serde_json::Value> = std::fs::read_to_string(dir.join("reports.json")).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default();
    let defs = (2..header.len()).map(|i| defs.get(i - 2).cloned().unwrap_or(serde_json::Value::Null)).collect();
    Ok((defs, header, rows))
}

/// A samples.csv header cell, quoted (RFC 4180) when it holds a comma or a quote, so that a
/// report called "Probe, speed" stays one column. A line break becomes a space.
fn header_cell(s: &str) -> String {
    let s = s.replace(['\r', '\n'], " ");
    if s.contains([',', '"']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s
    }
}

/// The cells of a samples.csv header line, as [`header_cell`] wrote them.
fn header_cells(line: &str) -> Vec<String> {
    let (mut out, mut cell, mut quoted) = (vec![], String::new(), false);
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                cell.push('"');
                chars.next();
            }
            '"' => quoted = !quoted,
            ',' if !quoted => out.push(std::mem::take(&mut cell)),
            c => cell.push(c),
        }
    }
    out.push(cell);
    out
}

/// The name in a samples.csv header cell, without its unit: "Lift [N]" is "Lift", and
/// "Lift [wing] [N]" is "Lift [wing]".
pub fn column_name(cell: &str) -> &str {
    cell.strip_suffix(']').and_then(|c| c.rsplit_once(" [")).map_or(cell, |(n, _)| n).trim()
}

/// The free body's motion in a run folder (`body.csv`): (time, state) per time step, as
/// written. Left out: a last line without its line end (a run that ended while writing it,
/// maybe inside a number), a line with a value that is not a finite number, and a line whose
/// time does not come after the one before.
pub fn read_body(dir: &Path) -> std::io::Result<Vec<(f64, RigidBodyState)>> {
    let t = std::fs::read_to_string(dir.join("body.csv"))?;
    let row = |l: &str| -> Option<(f64, RigidBodyState)> {
        let v: Vec<f64> = l.split(',').map(|x| x.trim().parse().ok().filter(|x: &f64| x.is_finite())).collect::<Option<_>>()?;
        let a = |i: usize| [v[i], v[i + 1], v[i + 2]];
        (v.len() == 1 + BODY_COLUMNS.len()).then(|| (v[0], RigidBodyState { pos: a(1), quat: [v[4], v[5], v[6], v[7]], vel: a(8), omega: a(11), acc: a(14), alpha: a(17) }))
    };
    let mut out: Vec<(f64, RigidBodyState)> = Vec::new();
    for r in t.split_inclusive('\n').skip(1).filter(|l| l.ends_with('\n')).filter_map(row) {
        if out.last().is_none_or(|p| r.0 > p.0) {
            out.push(r);
        }
    }
    Ok(out)
}

/// One hull pressure panel of a run (`panels.json`): a box in the body's geometry coordinates
/// and the mesh faces whose centres fell in it when the run laid the panels out.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PanelLayout {
    /// E.g. "P03-02": side (P port, S starboard, H both), station from aft, row from the keel.
    pub name: String,
    /// Box corners in the body's geometry coordinates [m].
    pub min: [f64; 3],
    pub max: [f64; 3],
    /// Mesh faces in the panel.
    pub faces: usize,
    /// Their area [m²].
    pub area: f64,
}

/// The hull panel pressures of a run ([`read_panels`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PanelRecord {
    pub panels: Vec<PanelLayout>,
    /// Time of each record [s], increasing.
    pub times: Vec<f64>,
    /// `pressure[record][panel]`: area-averaged pressure [Pa] (NaN when not a number).
    pub pressure: Vec<Vec<f64>>,
    /// `wetted[record][panel]`: area of the panel's faces whose cells are at least half water [m²].
    pub wetted: Vec<Vec<f64>>,
}

#[derive(Deserialize)]
struct PanelsFile {
    panels: Vec<PanelLayout>,
}

/// The hull panel pressures in a run folder (`panels.json`, `panels.csv`). Left out, as in
/// [`read_body`]: a last line without its line end, a line with the wrong number of values or
/// a time that is not a number, and a line whose time does not come after the one before. An
/// empty value reads as NaN.
pub fn read_panels(dir: &Path) -> std::io::Result<PanelRecord> {
    let text = std::fs::read_to_string(dir.join("panels.json"))?;
    let file: PanelsFile = serde_json::from_str(&text).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
    let t = std::fs::read_to_string(dir.join("panels.csv"))?;
    let n = file.panels.len();
    let mut r = PanelRecord { panels: file.panels, ..Default::default() };
    let value = |x: &str| if x.trim().is_empty() { Some(f64::NAN) } else { x.trim().parse().ok() };
    for l in t.split_inclusive('\n').skip(1).filter(|l| l.ends_with('\n')) {
        let Some(v) = l.trim_end().split(',').map(value).collect::<Option<Vec<f64>>>().filter(|v| v.len() == 1 + 2 * n && v[0].is_finite()) else {
            continue;
        };
        if r.times.last().is_some_and(|t| v[0] <= *t) {
            continue;
        }
        r.times.push(v[0]);
        r.pressure.push(v[1..=n].to_vec());
        r.wetted.push(v[n + 1..].to_vec());
    }
    Ok(r)
}

/// The file of a run's residuals ([`RunWriter::residuals`]).
pub const RESIDUALS: &str = "residuals.csv";
/// The ending of the columns of `residuals.csv` over their largest of the first 5 measurements.
const FIRST_5: &str = " (first 5)";
/// The ending of its columns as the solver measures them.
const NOT_NORMALISED: &str = " (off)";

/// A line of `residuals.csv`: the residuals of one iteration (a run in time: one time step).
#[derive(Clone, Debug, PartialEq)]
pub struct ResidualLine {
    pub step: u64,
    /// Simulated time, s.
    pub time: f64,
    /// Each equation's residual as the solver scales it, over its largest of the run's first 5
    /// measurements, and not normalised, in the order the solver gives them.
    pub values: Vec<(String, [f64; 3])>,
}

/// `line` with a value (or nothing) in each column of `equations`, three times over.
fn residual_line(equations: &[String], line: &ResidualLine) -> String {
    let values: Vec<f64> = (0..3).flat_map(|k| equations.iter().map(move |e| line.values.iter().find(|(x, _)| x == e).map_or(f64::NAN, |(_, v)| v[k]))).collect();
    report_line(line.step, line.time, &values)
}

/// The residuals a run saved (`residuals.csv`, [`RunWriter::residuals`]), oldest first; an
/// equation a line has no value of is left out of it.
pub fn read_residuals(dir: &Path) -> std::io::Result<Vec<ResidualLine>> {
    let t = std::fs::read_to_string(dir.join(RESIDUALS))?;
    let mut lines = t.lines();
    let head = header_cells(lines.next().unwrap_or_default());
    // each column after step and time: its equation and which of the three it is
    let columns: Vec<(String, usize)> = head
        .iter()
        .skip(2)
        .map(|c| match (c.strip_suffix(FIRST_5), c.strip_suffix(NOT_NORMALISED)) {
            (Some(e), _) => (e.to_string(), 1),
            (_, Some(e)) => (e.to_string(), 2),
            _ => (c.clone(), 0),
        })
        .collect();
    let mut equations: Vec<&str> = vec![];
    for (e, _) in &columns {
        if !equations.contains(&e.as_str()) {
            equations.push(e);
        }
    }
    let mut out = vec![];
    for l in lines.filter(|l| !l.trim().is_empty()) {
        let cells: Vec<&str> = l.split(',').collect();
        let num = |i: usize| cells.get(i).and_then(|c| c.trim().parse::<f64>().ok());
        let (Some(step), Some(time)) = (num(0), num(1)) else { continue };
        let mut values: Vec<(String, [f64; 3])> = equations.iter().map(|e| (e.to_string(), [f64::NAN; 3])).collect();
        for (i, (e, k)) in columns.iter().enumerate() {
            if let (Some(v), Some(slot)) = (num(i + 2), values.iter_mut().find(|(x, _)| x == e)) {
                slot.1[*k] = v;
            }
        }
        values.retain(|(_, v)| v.iter().any(|x| x.is_finite()));
        out.push(ResidualLine { step: step as u64, time, values });
    }
    Ok(out)
}

/// Writes one run's folder as the run goes.
pub struct RunWriter {
    pub dir: PathBuf,
    pub manifest: RunManifest,
    samples: std::io::BufWriter<std::fs::File>,
    /// `body.csv`, made at the first body state
    body: Option<std::io::BufWriter<std::fs::File>>,
    /// `panels.csv`, made by [`RunWriter::panel_layout`]
    panels: Option<std::io::BufWriter<std::fs::File>>,
    /// `reports.csv`, made at the first [`RunWriter::report_values`]: its columns (with each
    /// one's definition) and every line so far, to write it again when the columns change
    reports: Option<ReportFile>,
    /// `residuals.csv`, made at the first [`RunWriter::residuals`], with its equations
    residuals: Option<(Vec<String>, std::io::BufWriter<std::fs::File>)>,
    flushed_ms: u64,
    /// The first write that failed ([`RunWriter::failed`]).
    lost: Option<String>,
}

struct ReportFile {
    columns: Vec<(Column, serde_json::Value)>,
    rows: Vec<(u64, f64, Vec<f64>)>,
    file: std::io::BufWriter<std::fs::File>,
}

impl RunWriter {
    /// Make the next run folder in `output` and write the case as run (`case_toml`).
    pub fn create(output: &Path, mut manifest: RunManifest, case_toml: &str) -> std::io::Result<RunWriter> {
        let runs = runs_dir(output);
        std::fs::create_dir_all(&runs)?;
        let next = list(output).last().map(|(n, _)| n + 1).unwrap_or(1);
        // a folder another run made at the same moment is skipped
        let (n, dir) = (next..next + 1000)
            .map(|n| (n, runs.join(format!("{n:03}"))))
            .find(|(_, d)| std::fs::create_dir(d).is_ok())
            .ok_or_else(|| std::io::Error::other("no free run folder"))?;
        manifest.run = n;
        std::fs::create_dir_all(dir.join("fields"))?;
        std::fs::write(dir.join("case.fluidcraft.toml"), case_toml)?;
        let mut samples = std::io::BufWriter::new(std::fs::File::create(dir.join("samples.csv"))?);
        let head: Vec<String> = ["step".to_string(), "time [s]".to_string()].into_iter().chain(manifest.columns.iter().map(|c| header_cell(&format!("{} [{}]", c.name, c.unit)))).collect();
        writeln!(samples, "{}", head.join(","))?;
        let w = RunWriter { dir, manifest, samples, body: None, panels: None, reports: None, residuals: None, flushed_ms: now_ms(), lost: None };
        w.write_manifest()?;
        Ok(w)
    }

    /// Keep that writing `what` failed with `e`. The first failure of the run comes back as a line
    /// for the user, and later ones do not: a full disk fails every write after it.
    pub fn failed(&mut self, what: &str, e: &dyn std::fmt::Display) -> Option<String> {
        if self.lost.is_some() {
            return None;
        }
        self.lost = Some(format!("{what}: {e}"));
        Some(format!(
            "writing {what} to {} failed: {e}. The run goes on, but what it could not write is missing from its folder: free some space on that disk, or give the case another output folder",
            self.dir.display()
        ))
    }

    /// What the run could not write first, when a write of it failed.
    pub fn lost(&self) -> Option<&str> {
        self.lost.as_deref()
    }

    /// Write out what the CSV files hold so far.
    fn flush(&mut self) -> std::io::Result<()> {
        self.samples.flush()?;
        for f in self.body.iter_mut().chain(self.panels.iter_mut()).chain(self.reports.iter_mut().map(|r| &mut r.file)).chain(self.residuals.iter_mut().map(|r| &mut r.1)) {
            f.flush()?;
        }
        Ok(())
    }

    /// Flush the CSV files and put the body's motion and the panel pressures on the disk, so a
    /// restart file saved after this never continues from records that a crash could still lose.
    fn sync(&mut self) -> std::io::Result<()> {
        self.flush()?;
        for f in self.body.iter().chain(self.panels.iter()) {
            f.get_ref().sync_all()?;
        }
        Ok(())
    }

    /// The free body's state after a time step: one line of `body.csv` (made at the first one).
    pub fn body_state(&mut self, time: f64, s: &RigidBodyState) -> std::io::Result<()> {
        if self.body.is_none() {
            let mut b = std::io::BufWriter::new(std::fs::File::create(self.dir.join("body.csv"))?);
            writeln!(b, "time [s],{}", BODY_COLUMNS.join(","))?;
            self.body = Some(b);
        }
        let mut line = format!("{time:e}");
        for v in s.pos.iter().chain(&s.quat).chain(&s.vel).chain(&s.omega).chain(&s.acc).chain(&s.alpha) {
            line.push_str(&format!(",{v:e}"));
        }
        writeln!(self.body.as_mut().expect("made above"), "{line}")
    }

    /// The case's hull pressure panels, once the run has laid them out: `panels.json` and the
    /// header of `panels.csv` (a comma in a name becomes a semicolon there).
    pub fn panel_layout(&mut self, panels: &[PanelLayout]) -> std::io::Result<()> {
        write_whole(&self.dir.join("panels.json"), &serde_json::json!({ "panels": panels }))?;
        let mut f = std::io::BufWriter::new(std::fs::File::create(self.dir.join("panels.csv"))?);
        let name = |p: &PanelLayout| p.name.replace(',', ";");
        let head: Vec<String> = std::iter::once("time [s]".to_string())
            .chain(panels.iter().map(|p| format!("{} [Pa]", name(p))))
            .chain(panels.iter().map(|p| format!("{} wet [m2]", name(p))))
            .collect();
        writeln!(f, "{}", head.join(","))?;
        self.panels = Some(f);
        Ok(())
    }

    /// The panels' pressures [Pa] and wetted areas [m²] after a time step: one line of
    /// `panels.csv`, in single precision (a value that is not a number is left empty).
    pub fn panel_pressures(&mut self, time: f64, pressure: &[f64], wetted: &[f64]) -> std::io::Result<()> {
        let Some(f) = self.panels.as_mut() else {
            return Err(std::io::Error::other("the panels are not laid out (panel_layout)"));
        };
        let mut line = format!("{time:e}");
        for v in pressure.iter().chain(wetted).map(|v| *v as f32) {
            if v.is_finite() {
                line.push_str(&format!(",{v:e}"));
            } else {
                line.push(',');
            }
        }
        writeln!(f, "{line}")
    }

    /// The values of the reports computed on boundaries and derived parts at a sample: one line
    /// of `reports.csv`, a value for each of `columns` (each with its report's definition, for
    /// `reports.json`). When the columns are not those of the line before (reports added or
    /// taken away while the run goes), the file is written again with every column so far:
    /// earlier lines are empty in new columns, later ones in columns that went.
    pub fn report_values(&mut self, step: u64, time: f64, columns: &[(Column, serde_json::Value)], values: &[f64]) -> std::io::Result<()> {
        let has_them = self.reports.as_ref().is_some_and(|r| columns.iter().all(|c| r.columns.iter().any(|a| a.0 == c.0)));
        if !has_them {
            let (mut all, rows) = match self.reports.take() {
                Some(r) => (r.columns, r.rows),
                None => (vec![], vec![]),
            };
            let old = all.len();
            for c in columns {
                match all.iter_mut().find(|(a, _)| a.name == c.0.name) {
                    Some(a) => *a = c.clone(),
                    None => all.push(c.clone()),
                }
            }
            let rows: Vec<(u64, f64, Vec<f64>)> = rows.into_iter().map(|(s, t, mut v)| {
                v.resize(all.len().max(old), f64::NAN);
                (s, t, v)
            }).collect();
            self.rewrite_report_values(all, rows)?;
        }
        let r = self.reports.as_mut().expect("made above");
        let mut row = vec![f64::NAN; r.columns.len()];
        for (c, v) in columns.iter().zip(values) {
            if let Some(i) = r.columns.iter().position(|(a, _)| a.name == c.0.name) {
                row[i] = *v;
            }
        }
        writeln!(r.file, "{}", report_line(step, time, &row))?;
        r.rows.push((step, time, row));
        Ok(())
    }

    /// Write `reports.csv` again with these columns and these lines (step, time and a value for
    /// each column): the run's reports have changed.
    pub fn rewrite_report_values(&mut self, columns: Vec<(Column, serde_json::Value)>, rows: Vec<(u64, f64, Vec<f64>)>) -> std::io::Result<()> {
        // lines that wait for the disk go to the old file now: once the new one is there, they would be
        // written over it when the old one is closed
        if let Some(old) = self.reports.as_mut() {
            old.file.flush()?;
        }
        let defs: Vec<&serde_json::Value> = columns.iter().map(|(_, d)| d).collect();
        std::fs::write(self.dir.join("reports.json"), serde_json::to_string_pretty(&defs).unwrap_or_default())?;
        let mut file = std::io::BufWriter::new(std::fs::File::create(self.dir.join("reports.csv"))?);
        let head: Vec<String> =
            ["step".to_string(), "time [s]".to_string()].into_iter().chain(columns.iter().map(|(c, _)| header_cell(&format!("{} [{}]", c.name, c.unit)))).collect();
        writeln!(file, "{}", head.join(","))?;
        for (s, t, v) in &rows {
            writeln!(file, "{}", report_line(*s, *t, v))?;
        }
        // a run that has ended may write nothing after this
        file.flush()?;
        self.reports = Some(ReportFile { columns, rows, file });
        Ok(())
    }

    /// The columns of `reports.csv` so far, each with its report's definition.
    pub fn report_columns(&self) -> &[(Column, serde_json::Value)] {
        self.reports.as_ref().map_or(&[], |r| &r.columns)
    }

    /// The residuals of an iteration (time step): a line of `residuals.csv` (made at the first
    /// one). An equation the file has no column for yet gets one: the file is written again,
    /// the lines before empty in it.
    pub fn residuals(&mut self, line: &ResidualLine) -> std::io::Result<()> {
        if !self.residuals.as_ref().is_some_and(|(eq, _)| line.values.iter().all(|(e, _)| eq.contains(e))) {
            let (mut equations, before) = match self.residuals.take() {
                Some((eq, mut f)) => {
                    f.flush()?;
                    (eq, read_residuals(&self.dir)?)
                }
                None => (vec![], vec![]),
            };
            for (e, _) in &line.values {
                if !equations.contains(e) {
                    equations.push(e.clone());
                }
            }
            let mut f = std::io::BufWriter::new(std::fs::File::create(self.dir.join(RESIDUALS))?);
            let head: Vec<String> = ["step".to_string(), "time [s]".to_string()]
                .into_iter()
                .chain(["", FIRST_5, NOT_NORMALISED].iter().flat_map(|suffix| equations.iter().map(move |e| header_cell(&format!("{e}{suffix}")))))
                .collect();
            writeln!(f, "{}", head.join(","))?;
            for l in &before {
                writeln!(f, "{}", residual_line(&equations, l))?;
            }
            self.residuals = Some((equations, f));
        }
        let (equations, f) = self.residuals.as_mut().expect("made above");
        writeln!(f, "{}", residual_line(equations, line))
    }

    pub fn write_manifest(&self) -> std::io::Result<()> {
        write_manifest(&self.dir, &self.manifest)
    }

    pub fn sample(&mut self, step: u64, time: f64, values: &[f64]) -> std::io::Result<()> {
        let mut line = format!("{step},{time:e}");
        for v in values {
            line.push_str(&format!(",{v:e}"));
        }
        writeln!(self.samples, "{line}")?;
        self.manifest.steps = step;
        self.manifest.time = time;
        // other processes (Studio watching a detached run) see progress about every 2 s
        if now_ms().saturating_sub(self.flushed_ms) >= 2000 {
            self.flush()?;
            self.write_manifest()?;
            self.flushed_ms = now_ms();
        }
        Ok(())
    }

    /// Save a solver state (the bytes of a [`crate::checkpoint::Writer`]) to the history.
    pub fn save_state(&mut self, step: u64, time: f64, bytes: &[u8]) -> std::io::Result<()> {
        let file = format!("fields/{step:06}.fcck");
        crate::restart::write_atomic(&self.dir.join(&file), bytes)?;
        self.manifest.history.retain(|h| h.step != step);
        self.manifest.history.push(HistoryEntry { step, time, file });
        self.flush()?;
        self.write_manifest()
    }

    /// Save a restart file (a checkpoint started with [`crate::restart::writer`]) into
    /// `restart/`, keeping the newest `keep`.
    pub fn save_restart(&mut self, step: u64, time: f64, w: crate::checkpoint::Writer, keep: usize) -> std::io::Result<PathBuf> {
        // the samples and the body's motion up to this step first: a run continued from the
        // restart file takes the motion before it from body.csv
        self.sync()?;
        let d = crate::restart::RestartDir::new(self.dir.join("restart"), keep);
        let path = d.save(step, w)?;
        let kept: Vec<u64> = d.list().iter().map(|f| f.step).collect();
        self.manifest.restarts.retain(|h| h.step != step && kept.contains(&h.step));
        self.manifest.restarts.push(HistoryEntry { step, time, file: format!("restart/{}", path.file_name().and_then(|n| n.to_str()).unwrap_or_default()) });
        self.write_manifest()?;
        Ok(path)
    }

    /// A post file (`file`, relative to the run folder, already written) joins the list.
    pub fn add_post(&mut self, step: u64, time: f64, file: String) -> std::io::Result<()> {
        self.add_post_keeping(step, time, file, 0)
    }

    /// [`RunWriter::add_post`], then remove the oldest post files beyond the newest `keep`
    /// (0: keep all). The mesh files they share stay.
    pub fn add_post_keeping(&mut self, step: u64, time: f64, file: String, keep: usize) -> std::io::Result<()> {
        self.manifest.post.retain(|h| h.step != step);
        self.manifest.post.push(HistoryEntry { step, time, file });
        self.manifest.post.sort_by_key(|h| h.step);
        let mut gone = vec![];
        if keep > 0 && self.manifest.post.len() > keep {
            let n = self.manifest.post.len() - keep;
            gone = self.manifest.post.drain(..n).collect();
        }
        // the manifest first, so a reader never finds a listed file missing
        self.write_manifest()?;
        for h in gone {
            let file = self.dir.join(&h.file);
            // what was saved beside it goes with it: the particles (DEM and tracked ones), and what a
            // flow that a run ended with has on its boundaries
            let _ = std::fs::remove_file(file.with_extension("particles.json"));
            let _ = std::fs::remove_file(crate::boundary_values::BoundaryValues::beside(&file));
            let _ = std::fs::remove_file(file);
        }
        Ok(())
    }

    /// A picture of scene `scene` (`file`, relative to the run folder, already written) joins
    /// the list.
    pub fn add_picture(&mut self, scene: &str, step: u64, time: f64, file: String) -> std::io::Result<()> {
        self.manifest.pictures.retain(|p| !(p.scene == scene && p.step == step));
        self.manifest.pictures.push(PictureEntry { scene: scene.into(), step, time, file });
        self.write_manifest()
    }

    /// The run is over: `state` is "finished", "stopped" or "failed".
    pub fn finish(&mut self, state: &str, reason: Option<String>) -> std::io::Result<()> {
        self.manifest.state = state.into();
        self.manifest.reason = reason;
        self.manifest.finished_ms = Some(now_ms());
        // how it ended is written also when the last samples cannot be
        let samples = self.flush();
        self.write_manifest().and(samples)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_first_write_that_fails_is_told_once_and_remembered() {
        let out = std::env::temp_dir().join(format!("fluidcraft-lost-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        assert_eq!(w.lost(), None);
        // a folder with something in it where run.json should be: no system replaces it with a file
        std::fs::remove_file(w.dir.join("run.json")).unwrap();
        std::fs::create_dir_all(w.dir.join("run.json").join("x")).unwrap();
        let e = w.finish("finished", None).unwrap_err();
        let told = w.failed("run.json", &e).unwrap();
        assert!(told.contains("run.json") && told.contains(&w.dir.display().to_string()) && told.contains(&e.to_string()), "{told}");
        assert_eq!(w.failed("samples.csv", &e), None);
        assert_eq!(w.lost(), Some(format!("run.json: {e}").as_str()));
        std::fs::remove_dir_all(&out).ok();
    }

    /// Studio reads a run's file many times a second while the run writes it, and Windows does not replace a file that
    /// somebody has open. One write that got lost at the end would leave the run going for ever.
    #[test]
    fn a_runs_file_is_written_while_others_read_it() {
        use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
        let out = std::env::temp_dir().join(format!("fluidcraft-read-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        let (dir, done) = (w.dir.clone(), AtomicBool::new(false));
        // (what a reader gets is whole; at the moment the file is replaced it may get none)
        let read = || {
            while !done.load(Relaxed) {
                assert!(!read_manifest(&dir).is_err_and(|e| e.kind() == std::io::ErrorKind::InvalidData));
            }
        };
        let written = std::thread::scope(|t| {
            let readers = [t.spawn(read), t.spawn(read), t.spawn(read)];
            let written = (1..=100).try_for_each(|n| {
                w.manifest.steps = n;
                w.write_manifest()
            });
            done.store(true, Relaxed);
            readers.into_iter().for_each(|r| r.join().expect("a whole file"));
            written
        });
        written.unwrap();
        assert_eq!(read_manifest(&dir).unwrap().steps, 100);
        // and nothing is left beside it
        let files: Vec<_> = std::fs::read_dir(&dir).unwrap().flatten().map(|f| f.file_name().to_string_lossy().into_owned()).collect();
        assert!(!files.iter().any(|f| f.ends_with(".partial") || f.ends_with(".tmp")), "{files:?}");
        std::fs::remove_dir_all(&out).ok();
    }

    /// A run made before its case was saved is listed with the case, under its own number where
    /// that is free, and new runs count on from there.
    #[test]
    fn a_run_from_before_the_case_was_saved_goes_with_it() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-along-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (unsaved, out) = (dir.join("Untitled").join("out"), dir.join("out"));
        let run = |output: &Path| {
            let mut w = RunWriter::create(output, RunManifest::new(0, "fv_rans"), "").unwrap();
            w.finish("finished", None).unwrap();
            w.dir.clone()
        };
        let made: Vec<PathBuf> = (0..3).map(|_| run(&unsaved)).collect();
        assert!(list(&out).is_empty() && along(&out).is_empty());
        go_along(&out, "a.fluidcraft.toml", &made[1..2]).unwrap();
        assert_eq!(list(&out), [(2, made[1].clone())]);
        // the case's next run counts on
        let own = run(&out);
        assert_eq!(list(&out), [(2, made[1].clone()), (3, own.clone())]);
        // another case saved here: its run 3 meets the first one's, and it is told once
        for _ in 0..2 {
            go_along(&out, "b.fluidcraft.toml", &made[2..]).unwrap();
        }
        assert_eq!(list(&out), [(2, made[1].clone()), (3, own.clone()), (4, made[2].clone())]);
        // the first case saved as another file: a run that is here already keeps its number
        go_along(&out, "c.fluidcraft.toml", &[made[1].clone(), own]).unwrap();
        let of = |case: &str| along(&out).iter().filter(|a| a.case == case).map(|a| (a.run, a.folder.is_some())).collect::<Vec<_>>();
        assert_eq!(of("a.fluidcraft.toml"), [(2, true)]);
        assert_eq!(of("b.fluidcraft.toml"), [(4, true)]);
        assert_eq!(of("c.fluidcraft.toml"), [(2, true), (3, false)]);
        assert_eq!(list(&out).len(), 3);
        // a folder that is gone is not listed
        std::fs::remove_dir_all(&made[1]).unwrap();
        assert_eq!(list(&out).iter().map(|r| r.0).collect::<Vec<_>>(), [3, 4]);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn report_values_take_a_column_per_report_and_new_reports_add_columns() {
        let out = std::env::temp_dir().join(format!("fluidcraft-reports-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        let col = |n: &str, u: &str| (Column { name: n.into(), unit: u.into() }, serde_json::json!({ "name": n }));
        let a = [col("Inlet mass flow", "kg/s")];
        w.report_values(1, 0.1, &a, &[-2.0]).unwrap();
        w.report_values(2, 0.2, &a, &[f64::NAN]).unwrap();
        // a report added while the run goes: a new column from its first sample on
        let ab = [col("Inlet mass flow", "kg/s"), col("Pressure drop", "Pa")];
        w.report_values(3, 0.3, &ab, &[-2.5, 120.0]).unwrap();
        w.finish("finished", None).unwrap();
        let (defs, head, rows) = read_reports(&w.dir).unwrap();
        assert_eq!(head, ["step", "time [s]", "Inlet mass flow [kg/s]", "Pressure drop [Pa]"]);
        assert_eq!(defs, [serde_json::json!({ "name": "Inlet mass flow" }), serde_json::json!({ "name": "Pressure drop" })]);
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0][..3], [1.0, 0.1, -2.0]);
        assert!(rows[0][3].is_nan() && rows[1][2].is_nan());
        assert_eq!(rows[2], [3.0, 0.3, -2.5, 120.0]);
        // a run without such reports kept none
        let (d, h, r) = read_reports(&out).unwrap();
        assert!(d.is_empty() && h.is_empty() && r.is_empty());
        let _ = std::fs::remove_dir_all(&out);
    }

    /// The reports change after the run has ended: what the file has goes, and it can be read at once.
    #[test]
    fn report_values_are_written_again_when_the_reports_change() {
        let out = std::env::temp_dir().join(format!("fluidcraft-reports-again-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        let col = |n: &str, u: &str| (Column { name: n.into(), unit: u.into() }, serde_json::json!({ "name": n }));
        assert!(w.report_columns().is_empty());
        w.report_values(1, 0.1, &[col("Inlet mass flow", "kg/s")], &[-2.0]).unwrap();
        w.finish("finished", None).unwrap();
        let two = vec![col("Speed", "m/s"), col("Inlet mass flow", "kg/s")];
        w.rewrite_report_values(two.clone(), vec![(1, 0.1, vec![f64::NAN, -2.0]), (2, 0.2, vec![1.5, -2.5])]).unwrap();
        assert_eq!(w.report_columns(), two);
        let read = |w: &RunWriter| read_reports(&w.dir).unwrap();
        let (defs, head, rows) = read(&w);
        assert_eq!((defs, head), (two.iter().map(|c| c.1.clone()).collect(), ["step", "time [s]", "Speed [m/s]", "Inlet mass flow [kg/s]"].map(String::from).to_vec()));
        assert!(rows[0][2].is_nan() && rows[0][3] == -2.0 && rows[1] == [2.0, 0.2, 1.5, -2.5], "{rows:?}");
        // the run goes on: its lines follow, in the columns the file has
        w.report_values(3, 0.3, &two[1..], &[-3.0]).unwrap();
        w.finish("finished", None).unwrap();
        let rows = read(&w).2;
        assert!(rows.len() == 3 && rows[2][2].is_nan() && rows[2][3] == -3.0, "{rows:?}");
        let _ = std::fs::remove_dir_all(&out);
    }

    /// The reports change while the run goes, with lines that are not on the disk yet: they are not
    /// written over the new file.
    #[test]
    fn report_values_are_written_again_while_lines_wait_for_the_disk() {
        let out = std::env::temp_dir().join(format!("fluidcraft-reports-waiting-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        let col = |n: &str, u: &str| (Column { name: n.into(), unit: u.into() }, serde_json::json!({ "name": n }));
        let two = [col("Inlet mass flow", "kg/s"), col("Speed", "m/s")];
        for i in 1..=20 {
            w.report_values(i, 0.1 * i as f64, &two[..1], &[-2.0]).unwrap();
        }
        let rows = |n: u64| (1..=n).map(|i| (i, 0.1 * i as f64, vec![-2.0, i as f64])).collect::<Vec<_>>();
        w.rewrite_report_values(two.to_vec(), rows(20)).unwrap();
        w.report_values(21, 2.1, &two, &[-2.0, 21.0]).unwrap();
        w.finish("finished", None).unwrap();
        let (_, head, back) = read_reports(&w.dir).unwrap();
        assert_eq!(head, ["step", "time [s]", "Inlet mass flow [kg/s]", "Speed [m/s]"]);
        assert_eq!(back, (1..=21).map(|i| vec![i as f64, 0.1 * i as f64, -2.0, i as f64]).collect::<Vec<_>>());
        let _ = std::fs::remove_dir_all(&out);
    }

    #[test]
    fn residuals_are_kept_with_the_run_in_each_normalisation() {
        let out = std::env::temp_dir().join(format!("fluidcraft-residuals-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        let line = |step: u64, v: &[(&str, f64)]| ResidualLine { step, time: step as f64 * 0.5, values: v.iter().map(|(e, x)| (e.to_string(), [*x, x / 2.0, x * 10.0])).collect() };
        w.residuals(&line(1, &[("Continuity", 1.0), ("X momentum", 0.5)])).unwrap();
        w.residuals(&line(2, &[("Continuity", 0.1), ("X momentum", 0.05)])).unwrap();
        // an equation the run starts to solve later (a name with a comma too) gets columns
        w.residuals(&line(3, &[("Continuity", 0.01), ("X momentum", 0.005), ("Scalar a, b", 2.0)])).unwrap();
        w.finish("finished", None).unwrap();
        let head = std::fs::read_to_string(w.dir.join(RESIDUALS)).unwrap().lines().next().unwrap().to_string();
        assert!(head.starts_with("step,time [s],Continuity,X momentum,\"Scalar a, b\",Continuity (first 5),") && head.ends_with("\"Scalar a, b (off)\""), "{head}");
        let back = read_residuals(&w.dir).unwrap();
        assert_eq!(back.len(), 3);
        assert_eq!(back[0], line(1, &[("Continuity", 1.0), ("X momentum", 0.5)]));
        assert_eq!(back[2], line(3, &[("Continuity", 0.01), ("X momentum", 0.005), ("Scalar a, b", 2.0)]));
        // a run that measured none kept none
        assert!(read_residuals(&out).is_err());
        let _ = std::fs::remove_dir_all(&out);
    }

    #[test]
    fn saved_states_fall_due_by_steps_simulated_time_or_wall_clock() {
        let steps = FieldSaves::new(SaveFieldsSettings { every: 50.0, unit: SaveUnit::Steps, keep: 0 }, 100, 0.0);
        assert!(!steps.due(149, 9.0) && steps.due(150, 0.0));
        let mut sim = FieldSaves::new(SaveFieldsSettings { every: 0.1, unit: SaveUnit::SimSeconds, keep: 0 }, 0, 0.0);
        assert!(!sim.due(10, 0.09) && sim.due(11, 0.1000000001) && sim.due(11, 0.0999999999999));
        // the marks stay on whole intervals whatever the time step
        sim.saved(11, 0.13);
        assert!(!sim.due(12, 0.19) && sim.due(13, 0.2));
        // a run that takes many steps at a time asks how many are left to the next save
        assert_eq!((steps.due_in(100, 0.0, 1.0), steps.due_in(120, 0.0, 1.0), steps.due_in(150, 0.0, 1.0)), (Some(50), Some(30), Some(1)));
        for (step, time, dt) in [(12, 0.15, 0.01), (12, 0.15, 0.012), (12, 0.19, 0.1), (40, 0.13, 1e-4)] {
            let n = sim.due_in(step, time, dt).unwrap();
            assert!(sim.due(step + n, time + n as f64 * dt) && !sim.due(step + n - 1, time + (n - 1) as f64 * dt), "{n} steps of {dt} from {time}");
        }
        let wall = FieldSaves::new(SaveFieldsSettings { every: 10.0, unit: SaveUnit::WallMinutes, keep: 0 }, 0, 0.0);
        assert!(!wall.due(1_000_000, 1e6) && wall.due_in(0, 0.0, 1.0).is_none());
        let wall = FieldSaves::new(SaveFieldsSettings { every: 1e-9, unit: SaveUnit::WallMinutes, keep: 0 }, 0, 0.0);
        std::thread::sleep(std::time::Duration::from_millis(1));
        assert!(wall.due(1, 0.0));
        let off = FieldSaves::new(SaveFieldsSettings::OFF, 0, 0.0);
        assert!(!off.due(u64::MAX / 2, 1e9) && off.due_in(0, 0.0, 1.0).is_none());
        assert_eq!(SaveFieldsSettings::default().describe(), "every 10 min wall-clock, keeping the newest 10");
        assert_eq!(SaveFieldsSettings::sim_seconds(0.25).describe(), "every 0.25 s simulated, keeping all");
        assert_eq!(SaveFieldsSettings::OFF.describe(), "only the last state");
        // the case file's form
        let t: SaveFieldsSettings = serde_json::from_str(r#"{"every": 100, "unit": "steps"}"#).unwrap();
        assert_eq!(t, SaveFieldsSettings { every: 100.0, unit: SaveUnit::Steps, keep: 0 });
    }

    #[test]
    fn old_post_files_go_beyond_keep() {
        let out = std::env::temp_dir().join(format!("fluidcraft-results-keep-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        std::fs::create_dir_all(w.dir.join("post")).unwrap();
        for step in 1..=4u64 {
            let f = format!("post/{step:06}.fcpf");
            std::fs::write(w.dir.join(&f), b"x").unwrap();
            // the particles kept beside a saved state (DEM and tracked particles)
            std::fs::write(w.dir.join(&f).with_extension("particles.json"), b"x").unwrap();
            std::fs::write(w.dir.join(&f).with_extension("boundaries.fcck"), b"x").unwrap();
            w.add_post_keeping(step, step as f64, f, 2).unwrap();
        }
        let m = read_manifest(&w.dir).unwrap();
        assert_eq!(m.post.iter().map(|h| h.step).collect::<Vec<_>>(), [3, 4]);
        assert!(!w.dir.join("post/000002.fcpf").exists() && w.dir.join("post/000003.fcpf").exists());
        assert!(!w.dir.join("post/000002.particles.json").exists() && w.dir.join("post/000003.particles.json").exists());
        assert!(!w.dir.join("post/000002.boundaries.fcck").exists() && w.dir.join("post/000003.boundaries.fcck").exists());
        std::fs::remove_dir_all(&out).unwrap();
    }

    #[test]
    fn a_run_folder_round_trips() {
        let out = std::env::temp_dir().join(format!("fluidcraft-results-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut m = RunManifest::new(0, "lbm");
        m.columns = vec![Column { name: "Fx".into(), unit: "N".into() }];
        let mut w = RunWriter::create(&out, m.clone(), "x = 1\n").unwrap();
        assert_eq!(w.manifest.run, 1);
        w.sample(10, 0.5, &[1.25]).unwrap();
        w.save_state(10, 0.5, b"FCCK").unwrap();
        w.sample(20, 1.0, &[2.5]).unwrap();
        w.save_state(20, 1.0, b"FCCK").unwrap();
        w.finish("finished", Some("step limit".into())).unwrap();
        let w2 = RunWriter::create(&out, m, "").unwrap();
        assert_eq!(w2.manifest.run, 2);

        let runs = list(&out);
        assert_eq!(runs.iter().map(|r| r.0).collect::<Vec<_>>(), [1, 2]);
        let r = read_manifest(&runs[0].1).unwrap();
        assert_eq!((r.state.as_str(), r.steps, r.history.len()), ("finished", 20, 2));
        assert_eq!(r.latest().unwrap().step, 20);
        assert_eq!(r.nearest(0.6).unwrap().step, 10);
        let (head, rows) = read_samples(&runs[0].1).unwrap();
        assert_eq!(head, ["step", "time [s]", "Fx [N]"]);
        assert_eq!(rows, vec![vec![10.0, 0.5, 1.25], vec![20.0, 1.0, 2.5]]);
        assert_eq!(std::fs::read(runs[0].1.join("fields/000020.fcck")).unwrap(), b"FCCK");
        assert!(r.post.is_empty() && r.post_file(None).is_none());
        std::fs::remove_dir_all(&out).unwrap();
    }

    #[test]
    fn a_column_named_with_a_comma_or_a_bracket_stays_one_column() {
        let out = std::env::temp_dir().join(format!("fluidcraft-results-names-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut m = RunManifest::new(0, "fv_rans");
        m.columns = ["Probe, speed", "Lift [wing]", "Say \"hi\"", "Fx"].iter().map(|n| Column { name: n.to_string(), unit: "N".into() }).collect();
        let mut w = RunWriter::create(&out, m, "").unwrap();
        w.sample(1, 0.5, &[1.0, 2.0, 3.0, 4.0]).unwrap();
        w.finish("finished", None).unwrap();
        let (head, rows) = read_samples(&w.dir).unwrap();
        assert_eq!(head, ["step", "time [s]", "Probe, speed [N]", "Lift [wing] [N]", "Say \"hi\" [N]", "Fx [N]"]);
        assert_eq!(head.iter().map(|h| column_name(h)).collect::<Vec<_>>(), ["step", "time", "Probe, speed", "Lift [wing]", "Say \"hi\"", "Fx"]);
        assert_eq!(rows, vec![vec![1.0, 0.5, 1.0, 2.0, 3.0, 4.0]]);
        std::fs::remove_dir_all(&out).unwrap();
    }

    #[test]
    fn the_body_motion_round_trips() {
        let out = std::env::temp_dir().join(format!("fluidcraft-results-body-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        assert!(read_body(&w.dir).is_err(), "no body, no file");
        let states: Vec<(f64, RigidBodyState)> = (1..=3)
            .map(|k| {
                let x = k as f64;
                (1e-3 * x, RigidBodyState { pos: [x, -x, 0.1 * x], quat: [0.6, 0.8, 0.0, 0.0], vel: [1.0 / 3.0, 0.0, -9.80665 * x], omega: [0.0, 0.25 * x, 0.0], acc: [0.0, 0.0, -9.80665], alpha: [1e-17, 0.0, 3.5] })
            })
            .collect();
        for (t, s) in &states {
            w.body_state(*t, s).unwrap();
        }
        w.finish("finished", None).unwrap();
        // to the last bit
        assert_eq!(read_body(&w.dir).unwrap(), states);
        // left out: a value that is not a number, a time that goes back, and a last line
        // without its end (cut inside its last number by a run that ended while writing it);
        // a good line after the bad ones still reads
        let text = |t: f64, s: &RigidBodyState| {
            let mut l = format!("{t:e}");
            for v in s.pos.iter().chain(&s.quat).chain(&s.vel).chain(&s.omega).chain(&s.acc).chain(&s.alpha) {
                l.push_str(&format!(",{v:e}"));
            }
            l
        };
        let s = states[2].1;
        let nan = RigidBodyState { acc: [0.0, 0.0, f64::NAN], ..s };
        let next = (5e-3, RigidBodyState { pos: [4.0, -4.0, 0.4], ..s });
        let cut = text(6e-3, &s);
        let mut f = std::fs::OpenOptions::new().append(true).open(w.dir.join("body.csv")).unwrap();
        write!(f, "{}\n{}\n{}\n{}", text(4e-3, &nan), text(2e-3, &s), text(next.0, &next.1), &cut[..cut.len() - 2]).unwrap();
        drop(f);
        let mut expected = states.clone();
        expected.push(next);
        assert_eq!(read_body(&w.dir).unwrap(), expected);
        let head = std::fs::read_to_string(w.dir.join("body.csv")).unwrap().lines().next().unwrap().to_string();
        assert!(head.starts_with("time [s],x [m],") && head.ends_with(",alpha_z [rad/s2]"), "{head}");
        std::fs::remove_dir_all(&out).unwrap();
    }

    #[test]
    fn the_panel_pressures_round_trip() {
        let out = std::env::temp_dir().join(format!("fluidcraft-results-panels-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
        assert!(read_panels(&w.dir).is_err(), "no panels, no files");
        assert!(w.panel_pressures(1e-3, &[1.0], &[1.0]).is_err(), "not laid out");
        let panels = vec![
            PanelLayout { name: "P01-01".into(), min: [-4.0, 0.0, -1.0], max: [-3.75, 1.0, -0.75], faces: 12, area: 0.0625 },
            PanelLayout { name: "Hull, aft".into(), min: [-4.0, -1.0, -1.0], max: [-3.75, 0.0, -0.75], faces: 3, area: 0.015625 },
        ];
        w.panel_layout(&panels).unwrap();
        // values a float holds exactly; a pressure that is not a number is left empty
        w.panel_pressures(1e-3, &[1.5e5, f64::NAN], &[0.0625, 0.0]).unwrap();
        w.panel_pressures(2e-3, &[-12.5, 3.0], &[0.03125, 0.015625]).unwrap();
        w.finish("finished", None).unwrap();
        let r = read_panels(&w.dir).unwrap();
        assert_eq!(r.panels, panels);
        assert_eq!(r.times, [1e-3, 2e-3]);
        assert_eq!(r.pressure[0][0], 1.5e5);
        assert!(r.pressure[0][1].is_nan());
        assert_eq!((r.pressure[1].clone(), r.wetted.clone()), (vec![-12.5, 3.0], vec![vec![0.0625, 0.0], vec![0.03125, 0.015625]]));
        let head = std::fs::read_to_string(w.dir.join("panels.csv")).unwrap().lines().next().unwrap().to_string();
        assert_eq!(head, "time [s],P01-01 [Pa],Hull; aft [Pa],P01-01 wet [m2],Hull; aft wet [m2]");
        // left out: a line with a value missing, a time that goes back, a last line cut short
        let mut f = std::fs::OpenOptions::new().append(true).open(w.dir.join("panels.csv")).unwrap();
        write!(f, "3e-3,1,2,3\n1.5e-3,1,2,3,4\n4e-3,5,6,7,8\n5e-3,1,2,3,").unwrap();
        drop(f);
        let r = read_panels(&w.dir).unwrap();
        assert_eq!(r.times, [1e-3, 2e-3, 4e-3]);
        assert_eq!((r.pressure[2].clone(), r.wetted[2].clone()), (vec![5.0, 6.0], vec![7.0, 8.0]));
        std::fs::remove_dir_all(&out).unwrap();
    }

    #[test]
    fn manifests_read_with_and_without_post_files() {
        let mut m = RunManifest::new(3, "fv_rans");
        let text = serde_json::to_string(&m).unwrap();
        assert!(!text.contains("\"post\""), "no post files, no key: {text}");
        // a run.json from before post files existed
        let old: RunManifest = serde_json::from_str(&text).unwrap();
        assert_eq!(old, m);
        m.post = vec![HistoryEntry { step: 20, time: 2.0, file: "post/000020.fcpf".into() }, HistoryEntry { step: 10, time: 1.0, file: "post/000010.fcpf".into() }];
        let back: RunManifest = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        assert_eq!(back.format, RESULT_FORMAT);
        assert_eq!(back.post_file(None).unwrap().step, 20);
        assert_eq!(back.post_file(Some(10)).unwrap().file, "post/000010.fcpf");
        assert!(back.post_file(Some(15)).is_none());

        let out = std::env::temp_dir().join(format!("fluidcraft-results-post-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let mut w = RunWriter::create(&out, RunManifest::new(0, "lbm"), "").unwrap();
        w.add_post(20, 2.0, "post/000020.fcpf".into()).unwrap();
        w.add_post(10, 1.0, "post/000010.fcpf".into()).unwrap();
        w.add_post(20, 2.0, "post/000020.fcpf".into()).unwrap();
        let r = read_manifest(&w.dir).unwrap();
        assert_eq!(r.post.iter().map(|h| h.step).collect::<Vec<_>>(), [10, 20]);
        std::fs::remove_dir_all(&out).unwrap();
    }

    #[test]
    fn a_run_reference_from_before_pressure_and_viscosity_were_kept_still_reads() {
        // the four values a run kept from 0.10 on, as its run.json has them
        let old = r#"{"density":998.2,"speed":2.0,"area":0.8,"length":1.0}"#;
        let r: RunReference = serde_json::from_str(old).unwrap();
        assert_eq!((r.density, r.speed, r.area, r.length, r.pressure, r.viscosity), (998.2, 2.0, 0.8, 1.0, None, None));
        assert_eq!(serde_json::to_string(&r).unwrap(), old, "values a run did not keep are not written");
        // a manifest holding them reads back with them
        let mut m = RunManifest::new(1, "fv_rans");
        m.reference = Some(RunReference { pressure: Some(-75_000.0), viscosity: Some(1.0e-6), ..r });
        let text = serde_json::to_string(&m).unwrap();
        assert!(text.contains("\"pressure\":-75000.0") && text.contains("\"viscosity\":1e-6"), "{text}");
        assert_eq!(serde_json::from_str::<RunManifest>(&text).unwrap(), m);
    }
}
