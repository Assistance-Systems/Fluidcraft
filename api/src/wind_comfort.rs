// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs a study of the wind comfort round the buildings of a case ([`fluidcraft_case::wind_comfort`]): the wind
//! from each direction in turn, on a copy of the case turned on a turntable ([`fluidcraft::wind_comfort`]), in the
//! background. The session's own case is never changed.
//!
//! What was measured when the wind came from a direction is kept in the output folder, with a digest of all the flow
//! was made from. So the wind of the place and the standard can change without another run, a study that was stopped
//! goes on where it was, and a change of the case that changes the flow asks for new runs. Each direction is a case
//! of its own there, which can be opened to look at its flow.

use crate::commands::{cmd, io, resolve, state_error as state, ApiError, CommandSpec, NoParams, Output};
use crate::guard::lock;
use crate::mesh::Digest;
use crate::run::{RunRequest, RunState};
use crate::session::{Part, Session};
use fluidcraft::case::{Case, ReportKind, SceneKind, SolverMethod, TimeScheme};
use fluidcraft::reports::needs;
use fluidcraft::wind_comfort::WindPlan;
use fluidcraft_case::broadband::has_k_and_epsilon;
use fluidcraft_case::params::references_in;
use fluidcraft_case::wind_comfort::{gust_equivalent, read_hours, PointWind, WindClimate, WindComfort, WindStandard};
use fluidcraft_report::wind_comfort::{FromDirection, WindComfortReport, WindyPlace};
use fluidcraft_report::Lang;
use schemars::JsonSchema;
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::{json, Value};
use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

mod prepare;
mod since;
pub(crate) use prepare::of_template;
pub use prepare::{Prepare, StudySolver};
pub use since::Basis;

fn bad(m: impl Into<String>) -> ApiError {
    crate::commands::bad(m)
}

// ---------------------------------------------------------------- what is kept

/// The wind measured when it came from one direction, as the output folder keeps it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Measured {
    /// The bearing the wind came from, degrees clockwise from north.
    pub from: f64,
    /// The digest of all the flow was made from ([`key`]).
    pub key: String,
    /// The FluidCraft that ran it.
    pub version: String,
    /// How the run ended, in words.
    pub ended: String,
    /// How far the wind over the second half of the stretch it was measured in is from the wind over the first
    /// half, as a share of the speed; None when it was looked at once.
    pub drift: Option<f64>,
    /// How many times the flow was looked at.
    pub samples: usize,
    /// Wall-clock seconds of the run.
    pub seconds: f64,
    /// The heights above the ground, m.
    pub heights: Vec<f64>,
    /// For each height the mean wind at each point of the map, for 1 m/s at the inlet's reference height; null in
    /// the buildings.
    pub share: Vec<Vec<Option<f32>>>,
    /// Its standard deviation there, for the same wind: how gusty it is. None when the run had no measure of it.
    #[serde(default)]
    pub swings: Option<Vec<Vec<Option<f32>>>>,
    /// The case it was run for, to say what was changed since. Not known of one that FluidCraft 0.14.0 ran.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub basis: Option<Basis>,
}

impl Measured {
    /// Each version has its own cells and its own solver, so a map from the runs of two of them says so.
    fn is_of_another_version(&self) -> bool {
        !self.version.is_empty() && self.version != env!("CARGO_PKG_VERSION")
    }
}

/// The folder a case with the output folder `out` keeps its study in.
pub fn folder(out: &Path) -> PathBuf {
    out.join("wind_comfort")
}

/// What the files of the direction `from` are called: `from_030-5f2c81d0`, `from_022.5-5f2c81d0`. The end is the start
/// of its digest ([`key`]): a case with other buildings that shares the folder, or this one before a change, keeps files
/// of its own there.
fn file_stem(from: f64, key: &str) -> String {
    format!("{}-{}", first_stem(from), key.get(..8).unwrap_or(key))
}

/// What FluidCraft 0.14.0 called them: `from_030`, `from_022.5`.
fn first_stem(from: f64) -> String {
    let s = format!("from_{from:05.1}");
    s.strip_suffix(".0").map(str::to_string).unwrap_or(s)
}

/// The list of the other folders a study is kept in, in its own.
const ALONG: &str = "along.json";

/// The folders the study of a case with the output folder `out` is kept in: its own first, then those it wrote to before
/// the case was saved in the file it has.
fn folders(out: &Path) -> Vec<PathBuf> {
    let own = folder(out);
    let others: Vec<PathBuf> = std::fs::read_to_string(own.join(ALONG)).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default();
    std::iter::once(own).chain(others).collect()
}

/// Have what the study of a case has in the output folder `was` found from `out` too, where the case writes its results
/// from now on. Nothing is moved or copied, so a study that runs goes on, and what it finds is found as well.
fn go_along(was: &Path, out: &Path) -> std::io::Result<()> {
    let own = crate::session::absolute(&folder(out));
    let mut others = folders(out).split_off(1);
    let before = others.len();
    for f in folders(was).iter().map(|f| crate::session::absolute(f)) {
        if f != own && f.is_dir() && !others.contains(&f) {
            others.push(f);
        }
    }
    if others.len() == before {
        return Ok(());
    }
    std::fs::create_dir_all(&own)?;
    // whole or not at all, for a reader that looks in while it is written
    fluidcraft_case::restart::write_atomic(&own.join(ALONG), &serde_json::to_vec_pretty(&others).unwrap_or_default())
}

impl Session {
    /// The directions of the case's wind comfort study that have been run go with it to the file `to`.
    pub(crate) fn take_wind_comfort_to(&self, to: &Path) -> Result<(), String> {
        if self.case.wind_comfort.is_none() {
            return Ok(());
        }
        go_along(&self.output_dir(), &self.output_dir_of(Some(to))).map_err(|e| format!("the wind directions run so far could not be listed with the case: {e}"))
    }
}

/// A digest of all the flow of the wind from `from` is made from, and of where it is measured: the turned case but for
/// what only shows or stores results, the surfaces of its parts, and the points. `d` is a new one.
fn key(plan: &WindPlan, from: f64, mut d: Digest) -> String {
    let mut c = plan.case(from);
    // the settings a run takes: the tunnel's own copies of the grid, the collisions and the length may be old, and
    // the finite volumes read none of them
    c.tunnel = c.tunnel_opts();
    if c.solver.method.is_fv() {
        (c.tunnel.cells, c.tunnel.flow_throughs, c.tunnel.collision) = (0, 0.0, Default::default());
        c.tunnel.init.disturbance = 0.0;
    }
    c.tunnel.out = PathBuf::new();
    c.tunnel.parts.clear();
    for p in &mut c.setup.parts.0 {
        p.file = PathBuf::new();
    }
    (c.solver.autosave, c.solver.save_fields, c.solver.step_size) = (None, None, None);
    // a setting that has come since the first studies were run is left out where it does nothing, or they would no longer be
    // found (`a_study_that_an_older_version_ran_is_found`)
    let tunnel = as_json(&c.tunnel).replace(r#","disturbance":0.0"#, "");
    d.text(&tunnel).json(&c.setup).json(&c.solver).json(&c.active_mesh()).tris(&plan.surface);
    followed(&c, &mut d);
    stopped_by(&c, &mut d);
    for p in plan.points(from) {
        d.point(p);
    }
    d.hex()
}

/// What the boundaries of `c` name and a run looks up: the numbers of their tables, and the parameters of their functions.
fn followed(c: &Case, d: &mut Digest) {
    let (values, variables) = (c.parameter_values(), fluidcraft_case::function::names());
    for b in c.setup.regions.iter().flat_map(|r| r.boundaries.iter()) {
        for t in b.table_names().into_iter().filter_map(|n| c.tables.by_name(n)) {
            d.json(t).json(&*t.rows);
        }
        for n in b.functions.iter().flat_map(|f| references_in(&f.expression, &variables)) {
            d.text(&n).json(&values.get(&n).and_then(|v| v.as_ref().ok()));
        }
    }
}

/// What a run of `c` is stopped by: its criteria, the reports they look at, and what those are worked out from.
fn stopped_by(c: &Case, d: &mut Digest) {
    let stops = as_json(&c.stopping);
    let names = |text: &str, name: &str| text.contains(&as_json(name));
    let reports = c.reports_with_parameters();
    let mut watched: Vec<_> = reports.iter().filter(|r| names(&stops, &r.name)).collect();
    let mut k = 0;
    while let Some(r) = watched.get(k) {
        let more: Vec<_> = needs(r).iter().filter_map(|n| reports.by_name(n)).filter(|m| watched.iter().all(|w| w.name != m.name)).collect();
        watched.extend(more);
        k += 1;
    }
    d.text(&stops);
    for r in watched {
        let made = as_json(r);
        d.text(&made);
        if let ReportKind::Expression { parameters, .. } = &r.kind {
            d.json(parameters);
        }
        // where it is taken, and of what
        d.json(&c.derived_parts.iter().filter(|p| names(&made, &p.name)).collect::<Vec<_>>());
        d.json(&c.field_functions.iter().filter(|f| names(&made, &f.name)).collect::<Vec<_>>());
    }
}

fn as_json<T: Serialize + ?Sized>(v: &T) -> String {
    serde_json::to_string(v).unwrap_or_default()
}

/// Whether the parts face the same way in the case `was` that a direction was run in as in `now`: turned half round, they
/// have the digest they had in FluidCraft 0.14.0 ([`Digest::f64`]).
fn turned_alike(was: &Path, now: &Case) -> bool {
    let faces = |c: &Case| c.tunnel.parts.iter().map(|p| p.placement.rotate[2]).collect::<Vec<_>>();
    let was = std::fs::read_to_string(was).ok().and_then(|text| Case::from_toml(&text).ok());
    was.is_some_and(|was| faces(&was).iter().zip(faces(now)).all(|(a, b)| (a - b).to_radians().cos() > 0.0))
}

/// The wind at each point of the map from one direction, for each height.
pub type Wind<'a> = Cow<'a, [Vec<Option<f32>>]>;

/// A case's study with what is known of it: its plan and the directions measured for the case as it stands.
pub struct Known {
    pub plan: Arc<WindPlan>,
    /// For each bearing of the plan the digest its measurement must have.
    keys: Vec<String>,
    pub measured: Vec<Option<Arc<Measured>>>,
    /// The case each of those was measured in.
    cases: Vec<Option<PathBuf>>,
    /// The folders they are kept in ([`folders`]).
    folders: Vec<PathBuf>,
}

impl Known {
    /// The study of `case`, whose results are in the output folder `out`.
    pub fn of(case: &Case, out: &Path) -> Result<Known, String> {
        let settings = case.wind_comfort.as_ref().ok_or("the case has no wind comfort study (wind_comfort.set makes one)")?;
        let plan = Arc::new(WindPlan::new(case, settings)?);
        let keys: Vec<String> = plan.bearings.iter().map(|b| key(&plan, *b, Digest::default())).collect();
        let folders = folders(out);
        let all = |v: &[Vec<Option<f32>>]| v.len() == plan.heights.len() && v.iter().all(|s| s.len() == plan.map.len());
        // what the files called `stem` have measured, if it is of a case with the digest `key`
        let kept = |stem: PathBuf, key: &dyn Fn() -> String| {
            let file = |ending: &str| PathBuf::from(format!("{}{ending}", stem.display()));
            let m: Measured = serde_json::from_slice(&std::fs::read(file(".json")).ok()?).ok()?;
            let whole = m.heights == plan.heights && all(&m.share) && m.swings.as_deref().is_none_or(all) && m.key == key();
            whole.then(|| (Arc::new(m), file(".fluidcraft.toml")))
        };
        let read = |(from, now): (&f64, &String)| {
            folders.iter().find_map(|f| {
                let by_0_14 = || kept(f.join(first_stem(*from)), &|| key(&plan, *from, Digest::as_in_0_14())).filter(|(_, was)| turned_alike(was, &plan.case(*from)));
                kept(f.join(file_stem(*from, now)), &|| now.clone()).or_else(by_0_14)
            })
        };
        let (measured, cases) = plan.bearings.iter().zip(&keys).map(read).map(Option::unzip).unzip();
        Ok(Known { plan, keys, measured, cases, folders })
    }

    /// The directions that have been run, each with its case: that opens as any case and has the flow in it.
    pub fn flows(&self) -> impl Iterator<Item = (f64, &Path)> {
        self.plan.bearings.iter().zip(&self.cases).filter_map(|(from, case)| Some((*from, case.as_deref()?)))
    }

    /// The directions that another version of FluidCraft has run.
    pub fn of_other_versions(&self) -> impl Iterator<Item = &Measured> {
        self.measured.iter().flatten().map(|m| &**m).filter(|m| m.is_of_another_version())
    }

    /// Which versions those are and how many directions each has run, in words; None when this one ran them all.
    pub fn other_versions(&self, lang: Lang) -> Option<String> {
        let mut by: Vec<(&str, usize)> = vec![];
        for m in self.of_other_versions() {
            match by.iter_mut().find(|v| v.0 == m.version) {
                Some(v) => v.1 += 1,
                None => by.push((&m.version, 1)),
            }
        }
        let (all, own) = (self.measured.len(), env!("CARGO_PKG_VERSION"));
        let each = |(version, n): &(&str, usize)| match lang {
            Lang::En => format!("{n} of {all} directions {} run by FluidCraft {version}.", if *n == 1 { "was" } else { "were" }),
            Lang::Nb => format!("{n} av {all} retninger ble kjørt av FluidCraft {version}."),
        };
        let last = match lang {
            Lang::En => format!("This is {own}, and its cells and solver can give a slightly different wind."),
            Lang::Nb => format!("Dette er {own}, og cellene og løseren der kan gi en litt annen vind."),
        };
        (!by.is_empty()).then(|| by.iter().map(each).chain([last]).collect::<Vec<_>>().join(" "))
    }

    /// The bearings that have no measurement, by their number in the plan.
    pub fn missing(&self) -> Vec<usize> {
        (0..self.measured.len()).filter(|i| self.measured[*i].is_none()).collect()
    }

    /// The wind at each point from each of the directions, once every one is measured.
    pub fn shares(&self) -> Result<Vec<&[Vec<Option<f32>>]>, String> {
        let shares: Option<Vec<&[Vec<Option<f32>>]>> = self.measured.iter().map(|m| m.as_ref().map(|m| &m.share[..])).collect();
        shares.ok_or_else(|| {
            let left: Vec<String> = self.missing().iter().map(|i| format!("{}°", self.plan.bearings[*i])).collect();
            format!("the wind from {} has not been run (wind_comfort.start)", left.join(", "))
        })
    }

    /// The wind that counts at each point from each of the directions, by `settings`: the mean, or where gusts count and are
    /// harder to be in than it, the mean that is as hard ([`gust_equivalent`]).
    pub fn winds(&self, settings: &WindComfort) -> Result<Vec<Wind<'_>>, String> {
        let means = self.shares()?;
        if !settings.counts_gusts() {
            return Ok(means.into_iter().map(Cow::Borrowed).collect());
        }
        let counts = |(u, s): (&Option<f32>, &Option<f32>)| {
            let u = f64::from((*u)?);
            Some(s.map_or(u, |s| u.max(gust_equivalent(u, f64::from(s)))) as f32)
        };
        let of = |(m, means): (&Arc<Measured>, &[Vec<Option<f32>>])| {
            let swings = m.swings.as_ref().ok_or_else(|| {
                format!("the run of the wind from {}° does not tell how gusty it is, and gusts count here: run it again with a turbulence model that has the energy k, such as k-ω SST, or count the mean wind only (wind_comfort.set gusts)", m.from)
            })?;
            Ok(Cow::Owned(means.iter().zip(swings).map(|(u, s)| u.iter().zip(s).map(counts).collect()).collect()))
        };
        self.measured.iter().flatten().zip(means).map(of).collect()
    }

    /// What it is like at each point of the map by the case's settings (`settings`), once every direction is measured.
    pub fn judged(&self, settings: &WindComfort) -> Result<Vec<Option<PointWind>>, String> {
        let winds = self.winds(settings)?;
        let mut points = self.plan.judge(settings, &all(&winds))?;
        if settings.counts_gusts() {
            for (p, mean) in points.iter_mut().zip(self.plan.judge(settings, &self.shares()?)?) {
                if let (Some(p), Some(by_mean)) = (p, mean) {
                    p.mean = by_mean.mean;
                }
            }
        }
        Ok(points)
    }
}

/// Why the runs of the study of `case` will not tell the gusts that count in it, in words; None when they will, or when no
/// gusts count. A run in time shows its gusts, and a steady one has them in the energy of its turbulence model.
pub fn without_gusts(case: &Case) -> Option<String> {
    case.wind_comfort.as_ref().filter(|w| w.counts_gusts())?;
    let with = match case.solver.method {
        SolverMethod::FvRans { time: TimeScheme::Steady, turbulence } if !has_k_and_epsilon(turbulence.turbulence()) => turbulence.label(),
        SolverMethod::FvDensity { time: TimeScheme::Steady, .. } => "density-based",
        _ => return None,
    };
    Some(format!("Gusts count in this study, but its runs do not tell them (steady, {with}): take a turbulence model with the energy k, such as k-ω SST, or count the mean wind only."))
}

/// The winds of [`Known::winds`] as the plan reads them.
pub fn all<'a>(winds: &'a [Wind<'_>]) -> Vec<&'a [Vec<Option<f32>>]> {
    winds.iter().map(|w| &**w).collect()
}

// ---------------------------------------------------------------- the run

/// Where a study is.
#[derive(Clone, Debug)]
pub struct StudyProgress {
    /// The bearings it runs, in turn.
    pub todo: Vec<f64>,
    /// How each of them that is over ended: None well, else what went wrong.
    pub ended: Vec<Option<String>>,
    /// The step the run that is going has come to, and the most it can take when that is known.
    pub step: (usize, Option<usize>),
    /// "running", "finished" or "stopped".
    pub state: &'static str,
    pub elapsed_s: f64,
    /// Bumped at every change.
    pub seq: u64,
}

impl StudyProgress {
    /// The bearing that is being run.
    pub fn current(&self) -> Option<f64> {
        (self.state == "running").then(|| self.todo.get(self.ended.len()).copied()).flatten()
    }

    /// Wall-clock seconds until it is done, as far as the directions so far and the steps of the one that is going tell.
    pub fn seconds_left(&self) -> Option<f64> {
        let part = self.step.1.filter(|n| *n > 0).map_or(0.0, |n| (self.step.0 as f64 / n as f64).min(1.0));
        let done = self.ended.len() as f64 + part;
        (self.state == "running" && done > 0.02).then(|| self.elapsed_s * (self.todo.len() as f64 - done) / done)
    }
}

type Shared = Arc<(Mutex<StudyProgress>, Condvar)>;

/// A study that is running or has run.
pub struct StudyHandle {
    shared: Shared,
    stop: Arc<AtomicBool>,
}

fn update(sh: &Shared, f: impl FnOnce(&mut StudyProgress)) {
    let (m, cv) = &**sh;
    let mut g = lock(m);
    f(&mut g);
    g.seq += 1;
    cv.notify_all();
}

impl StudyHandle {
    /// Run the directions `todo` of `known` (their numbers in its plan) in the background, on copies of the case, and keep
    /// what they measure in `out`, with the `basis` of the study. `notify` is called at every change.
    fn start(known: &Known, basis: Basis, todo: Vec<usize>, out: &Path, notify: Option<Arc<dyn Fn() + Send + Sync>>) -> StudyHandle {
        let bearings: Vec<f64> = todo.iter().map(|i| known.plan.bearings[*i]).collect();
        let first = StudyProgress { todo: bearings, ended: vec![], step: (0, None), state: "running", elapsed_s: 0.0, seq: 0 };
        let shared: Shared = Arc::new((Mutex::new(first), Condvar::new()));
        let stop = Arc::new(AtomicBool::new(false));
        let jobs: Vec<(f64, String)> = todo.iter().map(|i| (known.plan.bearings[*i], known.keys[*i].clone())).collect();
        let job = Job { plan: known.plan.clone(), basis, dir: folder(out), shared: shared.clone(), stop: stop.clone(), started: Instant::now(), notify };
        // there from now on, for a case that is saved while the first direction runs ([`go_along`]); `run_one` says what is
        // wrong when it cannot be made
        let _ = std::fs::create_dir_all(&job.dir);
        std::thread::spawn(move || job.run_all(&jobs));
        StudyHandle { shared, stop }
    }

    pub fn progress<T>(&self, f: impl FnOnce(&StudyProgress) -> T) -> T {
        f(&lock(&self.shared.0))
    }

    pub fn running(&self) -> bool {
        self.progress(|p| p.state == "running")
    }

    /// Stop the direction that is going, and the study with it.
    pub fn stop(&self) {
        self.stop.store(true, Ordering::SeqCst);
    }

    /// Wait up to `t` until one more direction is over, or the study is.
    pub fn wait_change(&self, t: Duration) {
        let (m, cv) = &*self.shared;
        let g = lock(m);
        let done = g.ended.len();
        let _ = cv.wait_timeout_while(g, t, |p| p.ended.len() == done && p.state == "running");
    }
}

/// A study as its thread has it.
struct Job {
    plan: Arc<WindPlan>,
    basis: Basis,
    /// The folder what it finds is kept in.
    dir: PathBuf,
    shared: Shared,
    stop: Arc<AtomicBool>,
    started: Instant,
    notify: Option<Arc<dyn Fn() + Send + Sync>>,
}

impl Job {
    fn tell(&self, f: impl FnOnce(&mut StudyProgress)) {
        update(&self.shared, |p| {
            f(p);
            p.elapsed_s = self.started.elapsed().as_secs_f64();
        });
        if let Some(n) = &self.notify {
            n();
        }
    }

    fn run_all(&self, jobs: &[(f64, String)]) {
        for (from, key) in jobs {
            if self.stop.load(Ordering::SeqCst) {
                break;
            }
            self.tell(|p| p.step = (0, None));
            // a direction that fails, also by a fault of the program, leaves the others to run
            match crate::guard::attempt(|| self.run_one(*from, key)) {
                Ok(true) => self.tell(|p| p.ended.push(None)),
                // stopped on the way: it is not over
                Ok(false) => break,
                Err(e) => self.tell(|p| p.ended.push(Some(e))),
            }
        }
        let over = lock(&self.shared.0).ended.len() == jobs.len();
        self.tell(|p| p.state = if over { "finished" } else { "stopped" });
    }

    /// Run the wind from `from` and keep what it measures. False when it was stopped.
    fn run_one(&self, from: f64, key: &str) -> Result<bool, String> {
        let stem = file_stem(from, key);
        std::fs::create_dir_all(&self.dir).map_err(|e| format!("{}: {e}", self.dir.display()))?;
        let mut s = Session::default();
        s.case = self.plan.case(from);
        s.case.tunnel.out = PathBuf::from(&stem);
        // (the first scene of the flow is the one a case that has been run is opened at)
        let (scene, scenes) = (self.plan.scene(from), &mut s.case.scenes.0);
        scenes.retain(|x| x.name != scene.name);
        let at = scenes.iter().position(|x| x.kind != SceneKind::Geometry).unwrap_or(scenes.len());
        scenes.insert(at, scene);
        let file = self.dir.join(format!("{stem}.fluidcraft.toml"));
        s.case.save(&file).map_err(|e| format!("{}: {e}", file.display()))?;
        s.case_path = Some(file);
        s.remake_part()?;
        let _mesh = OwnMesh::of(&s);
        s.start_run()?;
        let r = s.run.as_ref().ok_or("the run did not start")?;
        r.request(RunRequest::MeasureWind(Arc::new(self.plan.points(from))));
        let w = r.watch();
        while r.progress(|p| p.state.active()) {
            if self.stop.load(Ordering::SeqCst) {
                r.request(RunRequest::Stop);
            }
            w.wait_end(Duration::from_millis(500));
            let now = r.progress(|p| (p.step, p.total_steps));
            if lock(&self.shared.0).step != now {
                self.tell(|p| p.step = now);
            }
        }
        let (state, ended, error, wind, seconds) = r.progress(|p| (p.state, p.reason.clone(), p.error.clone(), p.wind.clone(), p.elapsed_s));
        match state {
            RunState::Finished => {}
            RunState::Stopped => return Ok(false),
            _ => return Err(error.unwrap_or_else(|| "the run failed".into())),
        }
        let wind = wind.ok_or("the run ended before the wind was measured: let it go further (stopping criteria)")?;
        // four decimals: a part in a thousand of the wind at a head's height
        let kept = |v: &[f32]| self.plan.shares(v).into_iter().map(|s| s.into_iter().map(|v| v.map(|v| (v * 1e4).round() / 1e4)).collect()).collect();
        let (share, swings) = (kept(&wind.speed), wind.deviation.as_deref().map(kept));
        let m = Measured {
            from,
            key: key.into(),
            version: env!("CARGO_PKG_VERSION").into(),
            ended: ended.unwrap_or_default(),
            drift: wind.drift,
            samples: wind.samples,
            seconds,
            heights: self.plan.heights.clone(),
            share,
            swings,
            basis: Some(self.basis.clone()),
        };
        let file = self.dir.join(stem + ".json");
        let text = serde_json::to_string(&m).map_err(|e| e.to_string())?;
        std::fs::write(&file, text).map_err(|e| format!("{}: {e}", file.display()))?;
        Ok(true)
    }
}

/// The mesh of one direction, let go of when that has been run: nobody asks for it again, and those of a whole study would
/// fill the memory. One that was there before the run stays.
struct OwnMesh(Option<String>);

impl OwnMesh {
    fn of(s: &Session) -> OwnMesh {
        let r = crate::mesh::recipe(&s.case, &s.case.solver.mesh, s.part_box());
        OwnMesh(r.ok().map(|r| r.inputs().hash()).filter(|h| crate::mesh::recall(h).is_none()))
    }
}

impl Drop for OwnMesh {
    fn drop(&mut self) {
        if let Some(hash) = &self.0 {
            crate::mesh::forget(hash);
        }
    }
}

// ---------------------------------------------------------------- commands

pub fn commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "wind_comfort.prepare",
            false,
            "Make the case's wind tunnel ready for a study of the wind comfort round its buildings, in one step: the ground at their feet with the roughness of the land, the wind over that land at the inlet, the room the guidelines ask for on every side (5 building heights, 15 behind, at most 3 % of the cross-section filled), a steady finite-volume run, and cells fine enough where people walk. The case needs only the buildings, at full size (parts.add, geometry.import_buildings, or a file: the unit matters); the speed and everything else in the case stay. Run again with another land or fidelity, it changes only what depends on them. Returns what was done, the directions with the cells and the time of each, and anything that is in the way. Then wind_comfort.climate and wind_comfort.start.",
            prepare::prepare,
        ),
        cmd(
            "wind_comfort.set",
            false,
            "Set up a study of the wind comfort of pedestrians round the case's buildings, or change it: the directions the wind is run from, the standard its classes come from (NEN 8100, Lawson, Lawson LDDC), and the ground the map is of. The flow is run for the wind from each direction (wind_comfort.start), on a copy of the case with the buildings turned; the wind climate of the place (wind_comfort.climate) and the standard then say how often it blows too hard where people walk. Fields left out stay; null gives one back to its automatic choice. The case is a wind tunnel with the buildings on its ground and a wind profile at its inlet: wind_comfort.prepare makes it one. Returns the settings and the plan.",
            set,
        ),
        cmd(
            "wind_comfort.climate",
            false,
            "Give the study the wind of the place: how often the wind comes from each direction and how strong it is then, from a file of measured hours (a CSV file with one row an hour and columns for the wind speed and the direction it comes from, as seklima.met.no, KNMI and Open-Meteo give them; other column names with speed and direction). A Weibull distribution is fitted to the hours of each of the sectors. Another year or station needs no new runs. A climate you have as a table goes in with wind_comfort.set, climate.",
            climate,
        ),
        cmd(
            "wind_comfort.plan",
            true,
            "What the study will run: the directions with the cells, the memory and the time of each, those that have been run already, the points of the map, and how the case is turned. changed_since: what was changed in the case since the directions were run, so that they are to be run again. Check it before wind_comfort.start.",
            plan,
        ),
        cmd(
            "wind_comfort.start",
            false,
            "Run the directions of the study that have not been run for the case as it stands, one after the other in the background (the case itself is not changed). Each is kept in the output folder as it ends, so a study that is stopped goes on where it was. Follow it with wind_comfort.status.",
            start,
        ),
        cmd(
            "wind_comfort.status",
            true,
            "Where the study is: the direction that is running and how far it has come, those that are done, what went wrong with any that failed, and the time left. With wait_s, waits for the next direction to end.",
            status,
        ),
        cmd("wind_comfort.stop", false, "Stop the study and the direction that is running. The directions that are done are kept.", stop),
        cmd(
            "wind_comfort.report",
            false,
            "Write the study as a page of its own (HTML, one file, prints to PDF): the map of the classes with the buildings, how much of the ground is in each class, the windiest places, the wind rose of the place, and a map of the wind from each direction. In English or Norwegian. Needs every direction run and the wind climate, as wind_comfort.results does.",
            report,
        ),
        cmd(
            "wind_comfort.results",
            true,
            "What it is like to be on the ground round the buildings, once every direction has been run and the study has its wind climate: how much of the ground is in each class of the standard, how much is dangerous, the windiest places, the open land without the buildings to compare with, and what it is like at the places you name (at).",
            results,
        ),
    ]
}

/// A field that is left out, given back (null) or given.
fn given<'de, T: Deserialize<'de>, D: Deserializer<'de>>(d: D) -> Result<Option<Option<T>>, D::Error> {
    Option::<T>::deserialize(d).map(Some)
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Set {
    /// The directions the wind is run from, evenly spread from north, 4 to 36. 12 is the default; 16 and 36 are usual
    /// too. Each is a run of its own.
    pub directions: Option<usize>,
    /// `nen8100` (the Dutch standard; the default), `lawson` or `lawson_lddc` (its London Docklands form).
    pub standard: Option<WindStandard>,
    /// Height above the ground the wind is judged at, m. null: the standard's own, 1.75 m for NEN 8100 and 1.5 m for
    /// Lawson.
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<f64>")]
    pub height: Option<Option<f64>>,
    /// The bearing the case's y axis points to, degrees clockwise from north. null: north for buildings that stand as
    /// they were drawn, and as far round as they have been turned about z (or imported turned, `wind_from` of
    /// geometry.import_buildings).
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<f64>")]
    pub y_axis: Option<Option<f64>>,
    /// The ground the map is of, `[x_min, y_min, x_max, y_max]` in metres. null: round the buildings, as far to each
    /// side as the tallest is high.
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<[f64; 4]>")]
    pub area: Option<Option<[f64; 4]>>,
    /// Metres from one point of the map to the next. null: a round number that gives up to 150 along its longer side.
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<f64>")]
    pub spacing: Option<Option<f64>>,
    /// Whether gusts count: the wind at a place is then the gust-equivalent mean, (mean + 3.5 standard deviations)/1.85,
    /// where that is above the mean. null: as the standard has it, true for `lawson_lddc` and false for the others.
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<bool>")]
    pub gusts: Option<Option<bool>>,
    /// The wind of the place as a table: `{"place": "Bergen, Florida", "sectors": [{"from": 0, "percent": 6.1, "scale":
    /// 3.9, "shape": 1.8}, …]}`, `from` the bearing the wind comes from, `percent` of the time, and the Weibull
    /// distribution of its speed (m/s) at `height` (10 m) over land with the `roughness_length` of the weather station
    /// (0.03 m). wind_comfort.climate makes it from measured hours. null takes it away.
    #[serde(default, deserialize_with = "given")]
    #[schemars(with = "Option<WindClimate>")]
    pub climate: Option<Option<WindClimate>>,
    /// true takes the study out of the case.
    #[serde(default)]
    pub remove: bool,
}

/// The study's settings with the changes of `p`.
fn changed(old: Option<&WindComfort>, p: Set) -> WindComfort {
    let mut w = old.cloned().unwrap_or_default();
    w.directions = p.directions.unwrap_or(w.directions);
    w.standard = p.standard.unwrap_or(w.standard);
    w.height = p.height.unwrap_or(w.height);
    w.y_axis = p.y_axis.unwrap_or(w.y_axis);
    w.area = p.area.unwrap_or(w.area);
    w.spacing = p.spacing.unwrap_or(w.spacing);
    w.gusts = p.gusts.unwrap_or(w.gusts);
    if let Some(c) = p.climate {
        w.climate = c;
    }
    w
}

fn busy(s: &Session) -> Result<(), ApiError> {
    if s.wind_comfort.as_ref().is_some_and(StudyHandle::running) {
        return Err(state("the wind comfort study is running; wait for it or stop it first (wind_comfort.stop)"));
    }
    Ok(())
}

fn set(s: &mut Session, p: Set) -> Result<Output, ApiError> {
    if p.remove {
        busy(s)?;
        let had = s.case.wind_comfort.take().is_some();
        return Ok(json!({"removed": had}).into());
    }
    let w = changed(s.case.wind_comfort.as_ref(), p);
    if let Some(e) = w.problem() {
        return Err(bad(e));
    }
    // parts can be turned, a file read straight into the tunnel cannot
    crate::commands::keep_stl_part(s)?;
    s.case.wind_comfort = Some(w);
    let mut r = json!({"settings": settings(s)});
    // what stands in the way of a run is no reason to refuse the settings
    match Known::of(&s.case, &s.output_dir()) {
        Ok(k) => r["plan"] = summary(&k),
        Err(e) => r["not_ready"] = json!(e),
    }
    if let Some(note) = without_gusts(&s.case) {
        r["note"] = json!(note);
    }
    Ok(r.into())
}

/// The settings as the commands give them: the climate in short.
fn settings(s: &Session) -> Value {
    let Some(w) = &s.case.wind_comfort else { return Value::Null };
    let mut v = serde_json::to_value(w).unwrap_or_default();
    (v["height"], v["gusts"]) = (json!(w.height()), json!(w.counts_gusts()));
    if let Some(c) = &w.climate {
        v["climate"] = climate_json(c);
    }
    v
}

fn climate_json(c: &WindClimate) -> Value {
    json!({"place": c.place, "height_m": c.height, "roughness_length_m": c.roughness_length, "mean_ms": tidy(c.mean(), 2), "calm_percent": tidy(c.calm, 1), "sectors": c.sectors})
}

/// `v` with at most `decimals` decimals.
fn tidy(v: f64, decimals: i32) -> f64 {
    let k = 10f64.powi(decimals);
    (v * k).round() / k
}

/// A study's plan in short, with what has been run.
fn summary(k: &Known) -> Value {
    let p = &k.plan;
    let missing: Vec<f64> = k.missing().iter().map(|i| p.bearings[*i]).collect();
    json!({
        "directions": p.bearings,
        "to_run": missing,
        "y_axis_bearing": p.y_axis,
        "wind_ms": p.speed,
        "wind_height_m": p.wind.reference_height,
        "roughness_length_m": p.wind.roughness_length,
        "ground_m": p.ground,
        "map": {"first": p.map.first, "spacing": p.map.spacing, "count": p.map.count, "points": p.map.len(), "in_buildings": p.inside[0].iter().filter(|i| **i).count()},
    })
}

/// The study of the session's case, or why there is none.
fn known(s: &Session) -> Result<Known, ApiError> {
    Known::of(&s.case, &s.output_dir()).map_err(state)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ClimateFile {
    /// The file of measured hours (CSV, any of the usual separators, a decimal comma or point). A relative path is
    /// taken from the case file's folder.
    pub path: PathBuf,
    /// The name of the place or the weather station. Default: the file's name.
    pub place: Option<String>,
    /// The column with the wind speed. Left out: found by its name.
    pub speed: Option<String>,
    /// The column with the direction the wind comes from, degrees. Left out: found by its name.
    pub direction: Option<String>,
    /// How many sectors to sort the hours into, 4 to 36. Default: the study's directions.
    pub sectors: Option<usize>,
    /// The height the wind is measured at, m. Default 10.
    pub height: Option<f64>,
    /// The roughness length of the land round the weather station, m. Default 0.03, the open land a station should
    /// stand in.
    pub roughness_length: Option<f64>,
}

fn climate(s: &mut Session, p: ClimateFile) -> Result<Output, ApiError> {
    let path = resolve(s, &p.path);
    let bytes = std::fs::read(&path).map_err(|e| bad(format!("{}: {e} (a relative path is taken from the case file's folder)", path.display())))?;
    let columns = match (&p.speed, &p.direction) {
        (Some(a), Some(b)) => Some((a.as_str(), b.as_str())),
        (None, None) => None,
        _ => return Err(bad("give both columns, speed and direction, or neither")),
    };
    let read = read_hours(&String::from_utf8_lossy(&bytes), columns).map_err(|e| bad(format!("{}: {e}", path.display())))?;
    let mut w = s.case.wind_comfort.clone().unwrap_or_default();
    let place = p.place.unwrap_or_else(|| path.file_stem().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default());
    let sectors = p.sectors.unwrap_or(w.directions);
    if !WindComfort::DIRECTIONS.contains(&sectors) {
        return Err(bad("sectors must be 4 to 36"));
    }
    let mut c = WindClimate::from_hours(place, &read.hours, sectors).map_err(|e| bad(format!("{}: {e}", path.display())))?;
    c.height = p.height.unwrap_or(c.height);
    c.roughness_length = p.roughness_length.unwrap_or(c.roughness_length);
    if let Some(e) = c.problem() {
        return Err(bad(e));
    }
    let r = json!({"climate": climate_json(&c), "hours": read.hours.len(), "years": tidy(read.hours.len() as f64 / 8766.0, 1), "left_out": read.left_out, "columns": {"speed": read.speed_column, "direction": read.direction_column}});
    w.climate = Some(c);
    s.case.wind_comfort = Some(w);
    Ok(r.into())
}

/// What the wind from one of the directions takes to run.
#[derive(Clone, Debug, PartialEq)]
pub struct Outlook {
    /// The bearing the wind comes from.
    pub from: f64,
    /// How far the case is turned for it, degrees.
    pub turned: f64,
    pub done: bool,
    /// The cells of its mesh, when they can be told.
    pub cells: Option<usize>,
    /// Bytes.
    pub memory: u64,
    /// Seconds at most.
    pub seconds: Option<f64>,
    /// Why it cannot run.
    pub errors: Vec<String>,
}

/// What each direction of the study `k` takes: each has a domain, and so a mesh, of its own.
pub fn outlook(k: &Known) -> Vec<Outlook> {
    use rayon::prelude::*;
    let triangles = k.plan.surface.len();
    let each = |(i, from): (usize, &f64)| {
        let (lo, hi) = k.plan.bounds(*from);
        let mut one = Session::default();
        one.case = k.plan.case(*from);
        one.part = Some(Part { path: PathBuf::new(), triangles, size: [0, 1, 2].map(|a| hi[a] - lo[a]) });
        let e = one.estimate().map(|e| (e.cells, e.memory, e.seconds)).or_else(|| {
            let mesh = crate::mesh::status(&one.case, None, Some((lo, hi)), &one.case.solver.mesh).ok();
            one.fv_estimate_alone(mesh.as_ref()).map(|e| (e.cells, e.memory, with_the_mean(&e)))
        });
        Outlook {
            from: *from,
            turned: fluidcraft::wind_comfort::turn(*from, k.plan.y_axis),
            done: k.measured[i].is_some(),
            cells: e.map(|e| e.0),
            memory: e.map_or(0, |e| e.1),
            seconds: e.and_then(|e| e.2),
            errors: one.case.check().into_iter().filter(|i| i.error).map(|i| i.message).collect(),
        }
    };
    k.plan.bearings.par_iter().enumerate().map(each).collect()
}

/// Seconds a finite-volume run takes at most: a steady one goes on after its criteria until the mean wind holds still.
fn with_the_mean(e: &crate::cost::FvEstimate) -> Option<f64> {
    match (e.steps, e.seconds_per_step) {
        (Some(n), Some(s)) if !e.in_time && e.seconds.is_some_and(|t| t > 0.999 * n as f64 * s) => Some(crate::wind_points::latest_end(n) as f64 * s),
        // the clock ends it, or nothing is known
        _ => e.seconds,
    }
}

/// How long the directions that are left take at most, s; None when one of them cannot be told.
pub fn time_left(directions: &[Outlook]) -> Option<f64> {
    directions.iter().filter(|d| !d.done).map(|d| d.seconds).sum()
}

fn plan(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let k = known(s)?;
    let directions = outlook(&k);
    let each = |d: &Outlook| {
        let mut v = json!({"from": d.from, "turned": tidy(d.turned, 3), "done": d.done});
        if let Some(n) = d.cells {
            v["cells"] = json!(n);
            v["memory_gb"] = json!(tidy(d.memory as f64 / 1e9, 2));
        }
        if let Some(t) = d.seconds {
            v["seconds_at_most"] = json!(t.round());
        }
        if !d.errors.is_empty() {
            v["errors"] = json!(d.errors);
        }
        v
    };
    let ready = directions.iter().all(|d| d.errors.is_empty());
    let mut r = json!({"settings": settings(s), "plan": summary(&k), "directions": directions.iter().map(each).collect::<Vec<_>>(), "ready": ready});
    if let Some(t) = time_left(&directions).filter(|t| *t > 0.0) {
        r["time_at_most"] = json!(fluidcraft::preflight::duration(t));
    }
    if let Some(note) = without_gusts(&s.case) {
        r["note"] = json!(note);
    }
    let changed = tell_changes(s, &k, &mut r);
    r["next"] = json!(match (k.missing().is_empty(), s.case.wind_comfort.as_ref().is_some_and(|w| w.climate.is_some())) {
        (false, _) if changed => {
            "wind_comfort.start runs the directions for the case as it stands. Those from before are kept, and count again when what changed_since names is set back"
        }
        (false, _) => "wind_comfort.start runs the directions that are left",
        (true, true) => "wind_comfort.results says what it is like on the ground, wind_comfort.report draws the maps",
        (true, false) => "every direction has been run: give the study the wind of the place (wind_comfort.climate)",
    });
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Start {
    /// Run these directions only (bearings of the plan, degrees). Default: all that have not been run.
    pub from: Option<Vec<f64>>,
    /// Run also what has been run already.
    #[serde(default)]
    pub again: bool,
}

fn start(s: &mut Session, p: Start) -> Result<Output, ApiError> {
    busy(s)?;
    if s.running() {
        return Err(state("a run is going; stop it first (run.stop)"));
    }
    if s.study.as_ref().is_some_and(|x| x.running()) {
        return Err(state("a parameter study is running; wait for it or stop it (study.stop)"));
    }
    if let Some(m) = s.missing_for_run() {
        return Err(state(m));
    }
    if let Some(i) = s.case.check().into_iter().find(|i| i.error) {
        return Err(state(i.message));
    }
    let k = known(s)?;
    let bearings = &k.plan.bearings;
    let mut todo: Vec<usize> = match &p.from {
        None => (0..bearings.len()).collect(),
        Some(want) => want
            .iter()
            .map(|b| {
                let i = bearings.iter().position(|x| (x - b).abs() < 0.05);
                i.ok_or_else(|| bad(format!("the wind from {b}° is not one of the study's directions: {}", bearings.iter().map(|b| format!("{b}")).collect::<Vec<_>>().join(", "))))
            })
            .collect::<Result<_, _>>()?,
    };
    if !p.again {
        todo.retain(|i| k.measured[*i].is_none());
    }
    if todo.is_empty() {
        return Ok(json!({"started": false, "note": "every direction has been run for the case as it stands (again: true runs them once more)"}).into());
    }
    let r = json!({"started": true, "directions": todo.iter().map(|i| bearings[*i]).collect::<Vec<_>>(), "kept_in": folder(&s.output_dir()), "next": "call wind_comfort.status (with wait_s to wait) until state is finished"});
    s.wind_comfort = Some(StudyHandle::start(&k, Basis::of(&k.plan, &s.case, s.case_path.as_deref()), todo, &s.output_dir(), Some(s.notifier())));
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Status {
    /// Wait up to this many seconds (at most 300) for the next direction to end.
    pub wait_s: Option<f64>,
}

fn status(s: &mut Session, p: Status) -> Result<Output, ApiError> {
    if let (Some(h), Some(w)) = (&s.wind_comfort, p.wait_s) {
        h.wait_change(Duration::from_secs_f64(if w.is_finite() { w.clamp(0.0, 300.0) } else { 0.0 }));
    }
    let k = known(s)?;
    let mut r = json!({"state": "not started", "plan": summary(&k)});
    if let Some(h) = &s.wind_comfort {
        h.progress(|p| {
            r["state"] = json!(p.state);
            r["elapsed_s"] = json!(tidy(p.elapsed_s, 1));
            if let Some(from) = p.current() {
                r["running"] = json!({"from": from, "step": p.step.0, "of_at_most": p.step.1});
            }
            if let Some(t) = p.seconds_left() {
                r["time_left"] = json!(fluidcraft::preflight::duration(t));
            }
            let failed: Vec<Value> = p.todo.iter().zip(&p.ended).filter_map(|(b, e)| e.as_ref().map(|e| json!({"from": b, "error": e}))).collect();
            if !failed.is_empty() {
                r["failed"] = json!(failed);
            }
        });
    }
    r["done"] = json!(k.measured.iter().flatten().map(|m| measured_json(m)).collect::<Vec<_>>());
    tell_other_versions(&k, &mut r);
    tell_changes(s, &k, &mut r);
    Ok(r.into())
}

/// Have the answer `r` on the study `k` of the session's case say what was changed since its directions were run, when that is
/// why they are to be run again. Whether it is.
fn tell_changes(s: &Session, k: &Known, r: &mut Value) -> bool {
    if s.wind_comfort.as_ref().is_some_and(|h| h.running()) {
        return false;
    }
    let changed = k.changed(&s.case, s.case_path.as_deref());
    if !changed.is_empty() {
        r["changed_since"] = json!(changed);
    }
    !changed.is_empty()
}

/// Have the answer `r` on the study `k` say which directions another version of FluidCraft ran, and what to do about it.
fn tell_other_versions(k: &Known, r: &mut Value) {
    if let Some(t) = k.other_versions(Lang::En) {
        r["other_versions"] = json!(format!("{t} wind_comfort.start with those directions and again: true runs them with this version."));
    }
}

/// A direction that has been run, without its points.
fn measured_json(m: &Measured) -> Value {
    let mut v = json!({"from": m.from, "ended": m.ended, "drift_percent": m.drift.map(|d| tidy(100.0 * d, 2)), "samples": m.samples, "seconds": m.seconds.round()});
    if m.is_of_another_version() {
        v["run_by_version"] = json!(m.version);
    }
    v
}

fn stop(s: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let h = s.wind_comfort.as_ref().ok_or_else(|| state("no wind comfort study is running (wind_comfort.start)"))?;
    h.stop();
    for _ in 0..120 {
        if !h.running() {
            break;
        }
        h.wait_change(Duration::from_millis(500));
    }
    Ok(json!({"state": h.progress(|p| p.state)}).into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Results {
    /// Places to tell about, `[[x, y], …]` in metres in the axes of the case as it stands: the nearest point of the map.
    #[serde(default)]
    pub at: Vec<[f64; 2]>,
}

/// How the ground of a map is divided over the classes of a standard.
#[derive(Clone, Debug, PartialEq)]
pub struct Shares {
    /// Points in the open that have an answer.
    pub points: usize,
    /// For each class the share of them in it, 0 to 1.
    pub classes: Vec<f64>,
    /// For each danger limit the share of them past it (and not past the next).
    pub dangers: Vec<f64>,
}

/// How the points of `judged` are divided over the classes of `standard`.
pub fn shares(standard: WindStandard, judged: &[Option<PointWind>]) -> Shares {
    let known: Vec<&PointWind> = judged.iter().flatten().collect();
    let of = |f: &dyn Fn(&PointWind) -> bool| known.iter().filter(|p| f(p)).count() as f64 / known.len().max(1) as f64;
    Shares {
        points: known.len(),
        classes: (0..standard.classes().len()).map(|i| of(&|p| p.class == i)).collect(),
        dangers: (0..standard.dangers().len()).map(|i| of(&|p| p.danger == Some(i))).collect(),
    }
}

/// The windiest points of a map, the worst first, each at least `apart` metres from those before it.
pub fn windiest(plan: &WindPlan, judged: &[Option<PointWind>], most: usize, apart: f64) -> Vec<usize> {
    let mut order: Vec<(usize, f64)> = judged.iter().enumerate().filter_map(|(i, p)| p.map(|p| (i, p.strong))).collect();
    order.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    let mut found: Vec<usize> = vec![];
    for (i, _) in order {
        let p = plan.map.point(i);
        if found.iter().map(|j| plan.map.point(*j)).all(|q| (p[0] - q[0]).hypot(p[1] - q[1]) >= apart) {
            found.push(i);
            if found.len() == most {
                break;
            }
        }
    }
    found
}

/// What it is like at a point, as the commands give it.
fn point_json(standard: WindStandard, p: &PointWind) -> Value {
    let c = &standard.classes()[p.class];
    let mut v = json!({
        "class": c.name,
        "good_for": c.good_for,
        "percent_over": {"speed_ms": standard.classes()[0].speed, "percent": tidy(p.percent, 2)},
        "speed_passed_5_percent_ms": tidy(p.strong, 2),
        "mean_ms": tidy(p.mean, 2),
    });
    if let Some(d) = p.danger {
        v["danger"] = json!(standard.dangers()[d].what);
    }
    v
}

/// The distance between two of the windiest places a study names, m, at least.
fn apart(plan: &WindPlan) -> f64 {
    (4.0 * plan.map.spacing).max(5.0)
}

fn results(s: &mut Session, p: Results) -> Result<Output, ApiError> {
    let k = known(s)?;
    let w = s.case.wind_comfort.clone().unwrap_or_default();
    let judged = k.judged(&w).map_err(state)?;
    let winds = k.winds(&w).map_err(state)?;
    let sh = shares(w.standard, &judged);
    let classes: Vec<Value> = w.standard.classes().iter().zip(&sh.classes).map(|(c, v)| json!({"class": c.name, "good_for": c.good_for, "percent_of_ground": tidy(100.0 * v, 1)})).collect();
    let dangers: Vec<Value> = w.standard.dangers().iter().zip(&sh.dangers).map(|(c, v)| json!({"danger": c.what, "percent_of_ground": tidy(100.0 * v, 2)})).collect();
    let place = |i: usize| {
        let [x, y] = k.plan.map.point(i);
        let mut v = judged[i].as_ref().map_or(json!({"class": null}), |p| point_json(w.standard, p));
        if let Some(from) = k.plan.mostly_from(&w, &all(&winds), i) {
            v["hard_wind_mostly_from"] = json!(from);
        }
        (v["x"], v["y"]) = (json!(tidy(x, 3)), json!(tidy(y, 3)));
        v
    };
    let level = k.plan.level(&w).map_err(state)?;
    let mut at = vec![];
    for [x, y] in p.at {
        let i = k.plan.map.nearest(x, y).ok_or_else(|| bad(format!("({x}, {y}) is outside the map (wind_comfort.set area)")))?;
        let mut v = place(i);
        if k.plan.inside[level][i] {
            v["note"] = json!("in a building");
        }
        let from = |m: &Arc<Measured>| {
            let mut v = json!({"from": m.from, "share_of_inlet_wind": m.share[level][i]});
            if let Some(s) = &m.swings {
                v["deviation_share"] = json!(s[level][i]);
            }
            v
        };
        v["wind_by_direction"] = json!(k.measured.iter().flatten().map(from).collect::<Vec<_>>());
        at.push(v);
    }
    let mut r = json!({
        "standard": w.standard.label(),
        "height_m": w.height(),
        "climate": w.climate.as_ref().map(climate_json),
        "classes": classes,
        "dangers": dangers,
        "windiest": windiest(&k.plan, &judged, 5, apart(&k.plan)).into_iter().map(place).collect::<Vec<_>>(),
        "open_land": k.plan.open_land(&w).map(|p| point_json(w.standard, &p)),
        "directions": k.measured.iter().flatten().map(|m| measured_json(m)).collect::<Vec<_>>(),
        "note": format!("{} The ground is flat, and the wind of each direction is run once and scaled.", match w.counts_gusts() {
            true => "Gusts count: where (mean + 3.5 standard deviations)/1.85 is above the mean wind, that is the wind of the place.",
            false => "Mean wind: gusts are not in it (wind_comfort.set gusts).",
        }),
    });
    tell_other_versions(&k, &mut r);
    if !at.is_empty() {
        r["at"] = json!(at);
    }
    Ok(r.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Report {
    /// Where to write the page; `<output folder>/wind_comfort.html` by default.
    pub path: Option<PathBuf>,
    /// `en` (default) or `nb`.
    pub lang: Option<Lang>,
    /// The page's title; by default the case's name.
    pub title: Option<String>,
}

/// The page of the study `k` of `case`, by its settings as they stand. Err when a direction has not been run or the
/// wind of the place is not known.
pub fn page(case: &Case, k: &Known, lang: Lang, title: String) -> Result<String, String> {
    let w = case.wind_comfort.clone().unwrap_or_default();
    let (points, winds, level) = (k.judged(&w)?, k.winds(&w)?, k.plan.level(&w)?);
    let open = k.plan.wind.speed(1.0, k.plan.ground + w.height()) as f32;
    let mut notes: Vec<String> = k.other_versions(lang).into_iter().collect();
    if matches!(case.solver.method, SolverMethod::Lbm { .. }) && k.plan.wind.gusts.is_none() {
        notes.push(match lang {
            Lang::Nb => "Vinden kom inn uten vindkast, og da bremser ikke bakken den i Lattice Boltzmann-løseren. Dette er derfor et raskt overslag. Slå på vindkast på innløpet, eller kjør studien med volummetoden (finite volume), før du avgjør noe etter den.".to_string(),
            Lang::En => "The wind came in without gusts, and then the ground takes no speed off it in the lattice Boltzmann solver. So this is a quick estimate. Let gusts come in at the inlet, or run the study with the finite-volume solver, before you decide anything by it.".to_string(),
        });
    }
    let r = WindComfortReport {
        title,
        lang,
        solver: case.solver.method.describe(),
        notes,
        standard: w.standard,
        gusts: w.counts_gusts(),
        height: w.height(),
        climate: w.climate.clone().ok_or("the study has no wind climate of the place (wind_comfort.climate)")?,
        wind: k.plan.wind,
        speed: k.plan.speed,
        y_axis: k.plan.y_axis,
        map: k.plan.map,
        buildings: k.plan.buildings(level),
        windiest: windiest(&k.plan, &points, 5, apart(&k.plan)).into_iter().map(|i| WindyPlace { point: i, from: k.plan.mostly_from(&w, &all(&winds), i) }).collect(),
        open_land: k.plan.open_land(&w),
        directions: k
            .measured
            .iter()
            .flatten()
            .map(|m| FromDirection { from: m.from, share: m.share[level].iter().map(|v| v.map(|v| v / open)).collect(), drift: m.drift, samples: m.samples })
            .collect(),
        points,
        stamp: fluidcraft_report::Stamp::new(env!("CARGO_PKG_VERSION"), &case.to_toml().unwrap_or_default(), None),
    };
    Ok(fluidcraft_report::wind_comfort::render(&r))
}

fn report(s: &mut Session, p: Report) -> Result<Output, ApiError> {
    let k = known(s)?;
    let lang = p.lang.unwrap_or_default();
    let title = p.title.filter(|t| !t.trim().is_empty()).unwrap_or_else(|| {
        let what = if lang == Lang::Nb { "Vindkomfort" } else { "Wind comfort" };
        match s.case_path.as_ref().and_then(|f| f.file_name()).map(|f| f.to_string_lossy()) {
            Some(f) => format!("{what}: {}", f.split('.').next().unwrap_or(&f)),
            None => what.into(),
        }
    });
    let html = page(&s.case, &k, lang, title).map_err(state)?;
    let path = crate::commands::to_write(s, p.path, "wind_comfort.html");
    if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| io(format!("{}: {e}", d.display())))?;
    }
    std::fs::write(&path, html).map_err(|e| io(format!("{}: {e}", path.display())))?;
    Ok(json!({"wrote": path}).into())
}

/// Where the directions of a study are kept, and which case finds them.
#[cfg(test)]
mod folder_tests {
    use super::*;
    use crate::execute;

    fn run(s: &mut Session, id: &str, p: Value) -> Value {
        execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
    }

    /// A folder for one test, with folders to save cases in.
    fn dir_for(test: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("fluidcraft-wind-comfort-{test}-{}", std::process::id()));
        for f in ["town", "copy", "other"] {
            std::fs::create_dir_all(dir.join(f)).unwrap();
        }
        dir
    }

    /// An unsaved case of a house `height` m high, with a study of four directions, that writes under `dir`.
    fn house(dir: &Path, height: f64) -> Session {
        let mut s = Session::default();
        s.unsaved_output_root = Some(dir.join("FluidCraft"));
        run(&mut s, "parts.add", json!({"name": "House", "source": {"type": "box", "size": [8.0, 8.0, height]}, "placement": {"translate": [0.0, 0.0, height / 2.0]}}));
        run(&mut s, "wind_comfort.prepare", json!({"land": "farmland", "level": "draft"}));
        run(&mut s, "wind_comfort.set", json!({"directions": 4}));
        s
    }

    fn known_of(s: &Session) -> Known {
        Known::of(&s.case, &s.output_dir()).unwrap()
    }

    /// Keep the wind from direction `i` as a study of the case that writes to `study` does, as if it had been run: `share` of
    /// the inlet's all over the ground.
    fn keep(s: &Session, study: &Path, i: usize, share: f32) {
        let Known { plan, keys, .. } = known_of(s);
        let (from, heights) = (plan.bearings[i], plan.heights.clone());
        let share = vec![vec![Some(share); plan.map.len()]; heights.len()];
        let m = Measured {
            from,
            key: keys[i].clone(),
            version: env!("CARGO_PKG_VERSION").into(),
            ended: String::new(),
            drift: None,
            samples: 1,
            seconds: 1.0,
            heights,
            share,
            swings: None,
            basis: Some(Basis::of(&plan, &s.case, s.case_path.as_deref())),
        };
        std::fs::create_dir_all(study).unwrap();
        std::fs::write(study.join(file_stem(from, &keys[i]) + ".json"), serde_json::to_string(&m).unwrap()).unwrap();
    }

    /// The same with the names and the digest of FluidCraft 0.14.0, and the case that was run, as from `version`: a half.
    fn keep_as_0_14(s: &Session, study: &Path, i: usize, version: &str) {
        keep(s, study, i, 0.5);
        let Known { plan, keys, .. } = known_of(s);
        let (from, file) = (plan.bearings[i], study.join(file_stem(plan.bearings[i], &keys[i]) + ".json"));
        let was = serde_json::from_slice(&std::fs::read(&file).unwrap()).unwrap();
        let m = Measured { version: version.into(), key: key(&plan, from, Digest::as_in_0_14()), basis: None, ..was };
        std::fs::remove_file(&file).unwrap();
        std::fs::write(study.join(first_stem(from) + ".json"), serde_json::to_string(&m).unwrap()).unwrap();
        plan.case(from).save(&study.join(first_stem(from) + ".fluidcraft.toml")).unwrap();
    }

    /// The directions of the case that have been run, with the share of the inlet's wind each has.
    fn found(s: &Session) -> Vec<(f64, f32)> {
        known_of(s).measured.iter().flatten().map(|m| (m.from, m.share[0][0].unwrap())).collect()
    }

    /// Two cases that are not saved write to one folder, and so do two that are saved beside each other.
    #[test]
    fn two_cases_in_one_folder_keep_the_directions_of_each() {
        let dir = dir_for("two");
        let (low, high) = (house(&dir, 6.0), house(&dir, 9.0));
        let study = folder(&low.output_dir());
        assert_eq!(study, folder(&high.output_dir()));
        keep(&low, &study, 0, 0.25);
        keep(&high, &study, 0, 0.5);
        assert_eq!((found(&low), found(&high)), (vec![(0.0, 0.25)], vec![(0.0, 0.5)]));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_directions_that_have_been_run_stay_with_a_case_that_is_saved() {
        let dir = dir_for("saved");
        let mut s = house(&dir, 6.0);
        let first = folder(&s.output_dir());
        keep(&s, &first, 0, 0.25);
        run(&mut s, "case.save", json!({"path": dir.join("town/house.fluidcraft.toml")}));
        assert_ne!(folder(&s.output_dir()), first);
        // also one that a study which was running when the case was saved is done with later, and one run from the file
        keep(&s, &first, 1, 0.5);
        keep(&s, &folder(&s.output_dir()), 2, 0.75);
        let all = vec![(0.0, 0.25), (90.0, 0.5), (180.0, 0.75)];
        assert_eq!(found(&s), all);
        // each is opened where it is
        let folders: Vec<PathBuf> = known_of(&s).flows().map(|(_, case)| case.parent().unwrap().to_path_buf()).collect();
        assert_eq!(folders, [first.clone(), first, folder(&s.output_dir())]);

        // and in another file, by itself or as a copy, and when that is opened another day
        for (name, copy) in [("copy", true), ("other", false)] {
            let file = dir.join(name).join("house.fluidcraft.toml");
            run(&mut s, "case.save", json!({"path": file, "copy": copy}));
            let mut again = Session::default();
            run(&mut again, "case.open", json!({"path": file}));
            assert_eq!(found(&again), all, "{name}");
        }
        assert_eq!(found(&s), all);

        // another house has none of them, saved in the same folder or not
        let mut high = house(&dir, 9.0);
        run(&mut high, "case.save", json!({"path": dir.join("other/high.fluidcraft.toml")}));
        assert_eq!(found(&high), []);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The digests are those of FluidCraft 0.14.0 and of this version for the same case. When this fails, a setting has come
    /// into the case since, and every study that has been run would have to be run anew: leave it out in [`key`] where it does
    /// nothing.
    #[test]
    fn a_study_that_an_older_version_ran_is_found() {
        let dir = dir_for("older");
        let s = house(&dir, 6.0);
        let Known { plan, keys, .. } = known_of(&s);
        // (the wind from 270° leaves the house as it stands)
        assert_eq!((plan.bearings[3], &*key(&plan, 270.0, Digest::as_in_0_14()), &*keys[3]), (270.0, "4a31817cac43d01e", "9138ec91ed7a60a7"));

        let study = folder(&s.output_dir());
        keep_as_0_14(&s, &study, 1, env!("CARGO_PKG_VERSION"));
        keep_as_0_14(&s, &study, 3, "0.1.0");
        let k = known_of(&s);
        assert_eq!(found(&s), vec![(90.0, 0.5), (270.0, 0.5)]);
        assert_eq!(k.flows().map(|(_, case)| case.to_path_buf()).collect::<Vec<_>>(), ["from_090", "from_270"].map(|f| study.join(format!("{f}.fluidcraft.toml"))));
        // it says so of the one that another version ran
        assert_eq!(k.of_other_versions().map(|m| m.from).collect::<Vec<_>>(), [270.0]);
        let told = k.other_versions(Lang::En).unwrap();
        assert!(told.starts_with("1 of 4 directions was run by FluidCraft 0.1.0. This is "), "{told}");

        // run once more, it is this version's
        keep(&s, &study, 3, 0.75);
        assert_eq!((found(&s)[1], known_of(&s).other_versions(Lang::En)), ((270.0, 0.75), None));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// When a change of the case asks for every direction again, the study says what it was. Set back, they count again.
    #[test]
    fn what_was_changed_since_the_directions_were_run_is_told() {
        let dir = dir_for("since");
        let mut s = house(&dir, 6.0);
        let told = |s: &Session| known_of(s).changed(&s.case, s.case_path.as_deref()).iter().map(|c| c.text()).collect::<Vec<_>>();
        run(&mut s, "case.save", json!({"path": dir.join("town/house.fluidcraft.toml")}));
        assert_eq!(told(&s), [""; 0], "none has been run");
        let study = folder(&s.output_dir());
        (0..3).for_each(|i| keep(&s, &study, i, 0.5));
        assert_eq!(told(&s), [""; 0], "the case is as it was, and one is left");
        let was = s.case.clone();
        for (id, p, says) in [
            ("case.set", json!({"speed": 12.0}), &["Speed 10 → 12 m/s"][..]),
            ("wind_comfort.prepare", json!({"level": "standard"}), &["Fidelity Draft → Standard"]),
            (
                "wind_comfort.prepare",
                json!({"solver": "lattice"}),
                &["Solver Finite volume RANS, steady, k-ω SST → Lattice Boltzmann, cumulant (D3Q27)", "Wind gusts of boundary \"Inlet\" switched on"],
            ),
            ("wind_comfort.set", json!({"y_axis": 20.0}), &["Y axis points to automatic → 20°"]),
            ("wind_comfort.set", json!({"height": 2.0}), &["Height above the ground automatic → 2 m"]),
            ("parts.set", json!({"name": "House", "values": {"rotate.z": 15.0}}), &["Part \"House\" turned about Z 0° → 15°"]),
            ("parts.set", json!({"name": "House", "values": {"size.z": 7.0}}), &["Part \"House\" size along Z 6 → 7 m"]),
        ] {
            run(&mut s, id, p);
            assert_eq!((found(&s), told(&s)), (vec![], says.iter().map(|x| x.to_string()).collect()), "{id}");
            s.case = was.clone();
            assert_eq!((found(&s).len(), told(&s).len()), (3, 0), "{id}");
        }

        // agents are told too; and it is not said of another case that keeps its study in the same folder
        run(&mut s, "case.set", json!({"speed": 12.0}));
        for id in ["wind_comfort.plan", "wind_comfort.status"] {
            assert_eq!(run(&mut s, id, json!({}))["changed_since"], json!(["Speed 10 → 12 m/s"]), "{id}");
        }
        run(&mut s, "case.save", json!({"path": dir.join("town/other.fluidcraft.toml")}));
        assert_eq!((folder(&s.output_dir()), told(&s).len()), (study, 0));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Turned half round, the house and the points stand as they did but for the sign of every x and y.
    #[test]
    fn a_y_axis_that_points_the_other_way_leaves_no_direction_run() {
        let dir = dir_for("round");
        let mut s = house(&dir, 6.0);
        let study = folder(&s.output_dir());
        for by_0_14 in [false, true] {
            run(&mut s, "wind_comfort.set", json!({"y_axis": 0.0}));
            (0..4).for_each(|i| if by_0_14 { keep_as_0_14(&s, &study, i, "0.14.0") } else { keep(&s, &study, i, 0.5) });
            assert_eq!(found(&s).len(), 4, "{by_0_14}");
            run(&mut s, "wind_comfort.set", json!({"y_axis": 180.0}));
            assert_eq!(found(&s), [], "{by_0_14}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A case without a study, or with one that has run nothing, leaves no folder behind when it is saved.
    #[test]
    fn a_case_that_has_run_no_direction_gets_no_folder_for_them() {
        let dir = dir_for("none");
        let mut s = house(&dir, 6.0);
        run(&mut s, "case.save", json!({"path": dir.join("town/house.fluidcraft.toml")}));
        assert!(!folder(&s.output_dir()).exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::execute;

    /// What the wind from the north has to be measured on, for `c` as it stands.
    fn made_from(c: &Case) -> String {
        key(&WindPlan::new(c, c.wind_comfort.as_ref().unwrap()).unwrap(), 0.0, Digest::default())
    }

    /// A house in the finite volumes. The air behind it follows a parameter and the warmth of the wind a table, and the run
    /// stops when the drag per metre has settled.
    fn house() -> Case {
        let csv = std::env::temp_dir().join(format!("fluidcraft-wind-comfort-day-{}.csv", std::process::id()));
        std::fs::write(&csv, "t [s],T [°C]\n0,5\n60,9\n").unwrap();
        let mut s = Session::default();
        let ground = "Tunnel sides \u{2212}Z";
        for (id, p) in [
            ("parts.add", json!({"name": "House", "source": {"type": "box", "size": [8.0, 8.0, 6.0]}, "placement": {"translate": [0.0, 0.0, 3.0]}})),
            ("boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"})),
            ("boundary.type", json!({"region": "Tunnel", "name": ground, "type": "wall"})),
            ("region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 30.0, "x_max": 60.0, "y_min": 30.0, "y_max": 30.0, "z_min": 0.0, "z_max": 30.0}})),
            ("boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.1}})),
            ("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})),
            ("energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 280.0}})),
            ("parameter.add", json!({"name": "Half", "value": "3 Pa"})),
            ("parameter.add", json!({"name": "Suction", "value": "2 * Half"})),
            ("parameter.add", json!({"name": "Width", "value": "8 m"})),
            ("parameter.add", json!({"name": "Trees", "value": "12"})),
            ("boundary.function", json!({"region": "Tunnel", "name": "Outlet", "field": "pressure", "expression": "value - Suction * z / 10 m"})),
            ("table.import", json!({"path": csv, "name": "Day"})),
            ("boundary.thermal", json!({"region": "Tunnel", "name": "Inlet", "thermal": {"type": "temperature", "value": 280.0}})),
            ("boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "temperature", "table": {"name": "Day", "time": "t", "value": "T"}})),
            ("report.add", json!({"report": {"name": "Per metre", "type": "expression", "expression": "${Drag force} / Width"}})),
            ("stopping.add", json!({"criterion": {"name": "Settled", "type": "asymptotic", "report": "Per metre", "window": 50.0, "tolerance": 0.01, "relative": true, "basis": "iterations"}})),
            ("wind_comfort.set", json!({"directions": 4})),
        ] {
            execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {}", e.message));
        }
        std::fs::remove_file(&csv).unwrap();
        s.case.clone()
    }

    /// A direction is run again when what its run looks up by name is another, and only then.
    #[test]
    fn a_direction_is_run_again_when_what_its_run_looks_up_has_changed() {
        let case = house();
        let before = made_from(&case);
        assert_eq!(made_from(&case.clone()), before);
        let set = |c: &mut Case, name: &str, to: &str| c.parameters.0.iter_mut().filter(|p| p.name == name).for_each(|p| p.expression = to.into());
        type Change<'a> = (&'a str, bool, &'a dyn Fn(&mut Case));
        let changes: [Change; 7] = [
            ("the parameter of a boundary's function", true, &|c| set(c, "Suction", "7 Pa")),
            ("a parameter that one is worked out from", true, &|c| set(c, "Half", "4 Pa")),
            ("a number in the table a boundary follows", true, &|c| Arc::make_mut(&mut c.tables.0[0].rows)[1][1] = 10.0),
            ("the parameter of the report the run stops by", true, &|c| set(c, "Width", "9 m")),
            ("the report that one is worked out from", true, &|c| {
                for r in c.reports.0.iter_mut().filter(|r| r.name == "Drag force") {
                    r.kind = ReportKind::Force { direction: [0.0, 1.0, 0.0] };
                }
            }),
            ("a parameter the run does not use", false, &|c| set(c, "Trees", "13")),
            ("a picture", false, &|c| c.scenes.0.clear()),
        ];
        for (what, again, change) in changes {
            let mut c = case.clone();
            change(&mut c);
            assert_eq!(made_from(&c) != before, again, "{what}");
        }
    }
}
