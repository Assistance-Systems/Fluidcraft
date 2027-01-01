//! The run engine: runs a tunnel case on a background thread until its stopping criteria say
//! so, and reports what happens as [`RunEvent`]s. FluidCraft Studio turns the events into UI
//! updates; the session ([`RunHandle`]) keeps them for commands such as `run.status`. Both
//! go through [`spawn`], so a run behaves the same whoever starts it.
//!
//! The solver thread owns the [`TunnelCase`] (which may hold GPU resources) and answers
//! [`RunRequest`]s between chunks of about 100 ms. Field data (live snapshots, post files, VTK
//! files of finite-volume runs) is made by [`crate::fields`] for every solver.

use fluidcraft::case::{applicable, reports_for_run, should_stop, step_limit, Normalisation, ObjectList, Progress as StopProgress, Report, ReportContext, RunKind, Scene, SceneKind, SceneUpdate, Statics, StopCriterion};
pub use fluidcraft_case::Residual;
use fluidcraft::mean_wind::WindMean;
use fluidcraft::output::{write_vtk, Image};
use fluidcraft::tunnel::{read_for_run, Planes, Sample, TunnelCase, TunnelOpts};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;
use fluidcraft_case::restart::{Autosave, AutosaveSettings};
use fluidcraft_case::results::{FieldSaves, RunWriter, SaveFieldsSettings};
use crate::earlier::Earlier;
use crate::fields::{fields_due, lbm_snapshot, save_post, FieldSet, Sent};
use crate::guard::{caught, lock};
use crate::meshjob::Job;
use std::sync::mpsc::{channel, Receiver, Sender, TryRecvError};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

/// Time step and flow-through time (s) of a run of `case` as set up now, its part `size` (m
/// along X, Y, Z) across: the lattice's (the tunnel's length over the speed), or a
/// finite-volume run's in time (the physics' time step, 1 ms until it has one, and the domain
/// made around the part over the inflow speed). `None` without a part, and for a steady run,
/// which counts iterations.
pub fn timing(case: &fluidcraft::case::Case, size: Option<[f64; 3]>) -> Option<(f64, f64)> {
    let size = size?;
    match case.solver.method.run_kind() {
        RunKind::Lattice => {
            case.lattice_cells()?;
            let o = case.tunnel_opts();
            // (with finer boxes, the steps a run counts are those of the largest cells)
            let g = fluidcraft::tunnel::grids_of(size, &o)[0];
            let speed = case.tunnel.speed;
            // a wind profile over a tall domain lowers the lattice speed, and the step with it
            let u_lat = fluidcraft::tunnel::lattice_speed(&o, size);
            Some((g.dx * u_lat / speed, g.nx as f64 * g.dx / speed))
        }
        RunKind::Transient => {
            let region = case.setup.regions.get(0)?;
            let dt = case.setup.physics.by_name(&region.physics).map(|p| p.time_step.value).filter(|d| *d > 0.0).unwrap_or(1e-3);
            let speed = case.setup.inflow_speed(region).unwrap_or(case.tunnel.speed);
            Some((dt, fluidcraft::case::fv_flow_through_time(size, speed)))
        }
        RunKind::Steady => None,
    }
}

/// What a run needs.
#[derive(Clone)]
pub struct RunSpec {
    pub opts: TunnelOpts,
    pub gpu: bool,
    pub stopping: ObjectList<StopCriterion>,
    pub reports: ObjectList<Report>,
    /// Send [`RunEvent::Slice`]s for the live velocity scenes (Studio's live view), as often
    /// as each scene's update setting says.
    pub live_slices: bool,
    /// The case's scenes; their update settings time the live pictures and live fields.
    pub scenes: ObjectList<Scene>,
    /// Send [`RunEvent::Fields`] snapshots of every zone and field while the case runs (Studio's
    /// live view), when the scenes' update settings say ([`crate::fields::fields_due`], at most
    /// twice a second), and one when the run ends.
    pub live_fields: bool,
    /// Where the run's results go (see [`fluidcraft_case::results`]); None: nothing is written.
    pub record: Option<Record>,
    /// A finite-volume case: run through the solver contract instead of the lattice.
    pub fv: Option<crate::fv::FvJob>,
    /// Continue from this restart file instead of starting afresh (`run.resume`).
    pub resume: Option<PathBuf>,
    /// What it takes along of the run that saved that file.
    pub earlier: Option<Arc<Earlier>>,
    /// The setup's first part (name, surfaces): names the surfaces of a part read from one STL file.
    pub surface_part: Option<(String, Vec<String>)>,
    /// How far the run goes before it waits ([`Budget::Criteria`]: until its stopping criteria
    /// say so; Step on a case without a solution runs a few steps only).
    pub budget: Budget,
    /// How the case's residual plot scales the residuals: the lattice Boltzmann run's iteration
    /// table prints them so (a finite-volume run reads it from its case, for its Residual limit
    /// too).
    pub normalisation: Normalisation,
}

/// How far a run, or a stretch of it that goes on with its solution ([`RunRequest::More`]),
/// goes before it ends and waits: as STAR-CCM+'s Run (until the stopping criteria are met; a
/// limit such as Maximum steps counts every step of the run, also those of earlier stretches)
/// and Step (a number of steps, whatever the criteria say).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Budget {
    /// Until the stopping criteria say so (Run).
    #[default]
    Criteria,
    /// Until the stopping criteria say so, at most this many more steps (`run.more` with steps).
    AtMost(usize),
    /// Exactly this many steps, the stopping criteria ignored (Step); none: the solution is
    /// initialised and waits (Initialize).
    Exactly(usize),
}

impl Budget {
    /// Initialize: the run sets up its solution from the initial conditions and waits.
    pub const INITIALIZE: Budget = Budget::Exactly(0);

    /// Whether the stopping criteria end this stretch.
    pub fn criteria(self) -> bool {
        !matches!(self, Budget::Exactly(_))
    }

    /// The step this stretch ends at when it starts at step `from`, given the step limit the
    /// criteria give (`None`: they give none, the run goes on until one is met).
    pub fn end(self, from: usize, criteria: Option<usize>) -> Option<usize> {
        match self {
            Budget::Criteria => criteria,
            Budget::AtMost(n) => Some(criteria.map_or(from + n, |c| c.min(from + n))),
            Budget::Exactly(n) => Some(from + n),
        }
    }

    /// Why a stretch ended at its own end rather than at a criterion, with what a step is
    /// ("iteration", "time step", "step").
    pub fn reason(self, step: &str) -> String {
        let n = match self {
            Budget::Criteria => return "step limit".into(),
            Budget::INITIALIZE => return "initialised".into(),
            Budget::AtMost(n) | Budget::Exactly(n) => n,
        };
        let what = if n == 1 { step.to_string() } else { format!("{step}s") };
        match self {
            Budget::Exactly(_) => format!("Step: {n} {what} done"),
            _ => format!("{n} more {what} done"),
        }
    }

    /// Whether a run that ended for `reason` had done the steps it was asked for ([`Budget::reason`]), and would have gone on
    /// by its stopping criteria.
    pub fn gave(reason: &str) -> bool {
        let steps = reason.strip_suffix(" done").map(|r| r.strip_prefix("Step: ").unwrap_or(r));
        reason == "initialised" || steps.is_some_and(|r| r.split(' ').next().is_some_and(|n| n.parse::<usize>().is_ok()))
    }
}

/// A run that has ended goes on with its solution ([`RunRequest::More`]).
pub struct More {
    pub budget: Budget,
    /// The case's stopping criteria, reports and scenes as they are now: changes made since the
    /// run ended count.
    pub stopping: ObjectList<StopCriterion>,
    pub reports: ObjectList<Report>,
    pub scenes: ObjectList<Scene>,
    /// The finite-volume numerics as they are now: a change made while the run waited counts
    /// from its first step on.
    pub numerics: fluidcraft_case::numerics::FvNumerics,
    /// How the case's residual plot scales the residuals now ([`RunRequest::Normalisation`]).
    pub normalisation: Normalisation,
    /// Answered with the step limit of the new stretch when the run goes on, or why it does not
    /// (a stopping criterion is met already).
    pub reply: Sender<Result<Option<usize>, String>>,
}

/// Why a run that ended does not go on: `reason`, the stopping criterion that is met already.
pub fn met_already(reason: &str) -> String {
    format!("the stopping criterion \"{reason}\" is met already: change it to run on, or use Step (run.step), which ignores the stopping criteria")
}

/// The stopping criterion that an error of Run (`run.more`) says is met already, by name;
/// criteria that end a run together are joined with " and ". None for any other error.
pub fn met_in(error: &str) -> Option<&str> {
    [("the stopping criterion \"", "\" is met already"), ("the stopping criteria \"", "\" are met already")].into_iter().find_map(|(before, after)| {
        let named = error.strip_prefix(before)?;
        named.find(after).map(|end| &named[..end])
    })
}

/// A run's result folder, handed to the solver thread.
#[derive(Clone)]
pub struct Record {
    pub writer: Arc<Mutex<Option<RunWriter>>>,
    /// How often to save every zone and field (saved states; the last state is always saved).
    pub save_fields: SaveFieldsSettings,
    /// How often to save restart files into the run folder (and how many to keep).
    pub autosave: AutosaveSettings,
    /// The case as it runs, for the pictures its scenes save (Save a picture every) in a
    /// lattice Boltzmann run; a finite-volume run has its case in its job.
    pub case: Option<Arc<fluidcraft::case::Case>>,
}

impl Record {
    pub fn new(w: RunWriter, save_fields: SaveFieldsSettings) -> Record {
        Record { writer: Arc::new(Mutex::new(Some(w))), save_fields, autosave: AutosaveSettings::default(), case: None }
    }

    pub fn with_autosave(mut self, a: AutosaveSettings) -> Record {
        self.autosave = a;
        self
    }

    pub fn with_case(mut self, case: Option<Arc<fluidcraft::case::Case>>) -> Record {
        self.case = case;
        self
    }
}

/// Why a run cannot go on from the restart file `path`, which does not fit it (`e`). A new version of FluidCraft can mesh the
/// same case differently, so which one saved the file is said first, when it was another.
pub(crate) fn cannot_continue(path: &std::path::Path, e: &fluidcraft_case::CheckpointError) -> String {
    let own = env!("CARGO_PKG_VERSION");
    // (<run>/restart/<file>)
    let run = path.parent().and_then(|p| p.parent()).and_then(|run| fluidcraft_case::results::read_manifest(run).ok());
    match run.map(|m| m.fluidcraft_version).filter(|v| !v.is_empty() && v != own) {
        Some(other) => format!(
            "FluidCraft {other} saved this run, and {own} cannot go on with it: the two may mesh the same case differently. Start a new run (cannot continue from {}: {e})",
            path.display()
        ),
        None => format!("cannot continue from {}: {e}", path.display()),
    }
}

/// Open the restart file a run continues from.
pub(crate) fn open_resume(path: &std::path::Path) -> Result<(fluidcraft_case::restart::RestartInfo, fluidcraft_case::Reader), String> {
    fluidcraft_case::restart::open(path).map_err(|e| format!("cannot continue from {}: {e}", path.display()))
}

/// The result folder of a run as it goes.
struct Rec {
    w: RunWriter,
    saves: FieldSaves,
    /// Kinematic viscosity of the fluid, for the reference values of saved fields.
    nu: f64,
    autosave: Autosave,
    /// The probes that have columns in samples.csv, in column order, and the reports on named
    /// surfaces, whose columns come after them.
    started: crate::surface_reports::Started,
    /// The pictures the scenes save as the run goes.
    pictures: Option<crate::hardcopy::Pictures>,
}

/// Tell the user in the output window that the run could not write `what` to its folder, the first
/// time a write fails. The run goes on: its values stay in the window until it is closed.
pub(crate) fn written(w: &mut RunWriter, what: &str, r: std::io::Result<()>, sink: &dyn Fn(RunEvent)) {
    if let Some(n) = r.err().and_then(|e| w.failed(what, &e)) {
        sink(RunEvent::Note(n));
    }
}

/// End the run's folder in `state`. A run that could not write all of its results says so again
/// here: the first line about it may be hours old.
pub(crate) fn close(w: &mut RunWriter, state: &str, reason: String, sink: &dyn Fn(RunEvent)) {
    let known = w.lost().is_some();
    let r = w.finish(state, Some(reason));
    written(w, "how the run ended", r, sink);
    if let Some(l) = w.lost().filter(|_| known) {
        sink(RunEvent::Note(format!("some results of this run are missing from {}. The first that could not be written: {l}", w.dir.display())));
    }
}

impl Rec {
    /// The step up to which the run may go on without looking back here: the one whose flow is saved
    /// or drawn next by the count of the steps or their time. (What goes by the clock takes the flow as
    /// it is then.) Before a restart file, what is queued comes in: the file has the sample under way.
    fn hold(&self, case: &TunnelCase) -> usize {
        if case.in_flight() > 0 && self.autosave.due(case.step as u64) {
            return case.step;
        }
        let step = case.collected_steps() as u64;
        let time = step as f64 * case.dt;
        let next = [self.saves.due_in(step, time, case.dt), self.pictures.as_ref().and_then(|p| p.due_in(step, time, case.dt)), self.autosave.due_in(step)];
        next.into_iter().flatten().min().map_or(usize::MAX, |n| step.saturating_add(n) as usize)
    }

    fn sample(&mut self, x: &Sample, reports: &ObjectList<Report>, sink: &dyn Fn(RunEvent)) {
        let r = self.w.sample(x.step as u64, x.time, &crate::surface_reports::line_of(x, &self.started, false));
        written(&mut self.w, "samples.csv", r, sink);
        // the system reports, and what was made since the run started
        crate::surface_reports::write_values(&mut self.w, reports, &self.started, None, x, sink);
    }

    /// Save and draw what is due now that the results up to `step` (at time `time`) are in.
    fn state(&mut self, case: &mut TunnelCase, step: usize, time: f64, sink: &dyn Fn(RunEvent)) {
        // one snapshot of the fields for a saved state and the pictures due at this step
        let save_now = self.saves.due(step as u64, time);
        let draw_now = self.pictures.as_ref().is_some_and(|p| p.due(step as u64, time));
        if save_now || draw_now {
            let set = Arc::new(lbm_snapshot(case, self.nu));
            if save_now {
                // fields only: the whole lattice state of a large grid is gigabytes, and the
                // restart files are there to continue from
                self.save(case, Some(&*set), false, sink);
                self.saves.saved(step as u64, time);
            }
            if let Some(p) = self.pictures.as_mut().filter(|_| draw_now) {
                p.take(set, sink);
            }
        }
        if let Some(p) = self.pictures.as_mut() {
            p.collect(&mut self.w, sink);
        }
        if case.in_flight() == 0 && self.autosave.due(case.step as u64) {
            self.restart(case, sink);
        }
    }

    /// The residuals of a chunk, kept with the run (`residuals.csv`).
    fn residuals(&mut self, row: Option<ResidualRow>, sink: &dyn Fn(RunEvent)) {
        if let Some(row) = row {
            let r = self.w.residuals(&row.line());
            written(&mut self.w, "residuals.csv", r, sink);
        }
    }

    /// Save a restart file of the tunnel as it is now (all submitted steps).
    fn restart(&mut self, case: &mut TunnelCase, sink: &dyn Fn(RunEvent)) {
        let step = case.step as u64;
        self.autosave.saved(step);
        if !fluidcraft::lbm::restartable(case) {
            return;
        }
        let mut w = fluidcraft_case::restart::writer(step, case.step as f64 * case.dt);
        w.str("run/solver", "lbm");
        w.scope("flow", |w| fluidcraft::lbm::write_state_into(case, w));
        match self.w.save_restart(step, case.step as f64 * case.dt, w, self.autosave.settings.keep) {
            Ok(_) => {}
            Err(e) => sink(RunEvent::Note(format!("could not save the restart file: {e}"))),
        }
    }

    /// Save every field to the solution history, and with `state` the solver state too;
    /// `fields` is a snapshot of this moment when one was taken already.
    fn save(&mut self, case: &mut TunnelCase, fields: Option<&FieldSet>, state: bool, sink: &dyn Fn(RunEvent)) {
        if state {
            let b = fluidcraft::lbm::state_bytes(case);
            let t = case.step as f64 * case.dt;
            let r = self.w.save_state(case.step as u64, t, &b);
            written(&mut self.w, "the solver's state", r, sink);
        }
        let keep = self.saves.settings.keep;
        match fields {
            Some(f) => save_post(&mut self.w, f, keep, sink),
            None => save_post(&mut self.w, &lbm_snapshot(case, self.nu), keep, sink),
        }
    }
}

/// Why a lattice run whose sample `s` is no number failed.
fn diverged(s: &Sample) -> String {
    format!("{} (step {})", fluidcraft::tunnel::DIVERGED, s.step)
}

/// The one-click fix of a diverged lattice run: the finite-volume solver, which the case's
/// speed and viscosity do not limit the way a lattice grid is.
fn diverged_fix() -> fluidcraft_case::issue::Fix {
    fluidcraft_case::issue::Fix {
        label: "Switch to the finite-volume solver".into(),
        command: "solver.set".into(),
        params: serde_json::json!({"method": {"method": "fv_rans", "time": "steady"}}),
    }
}

fn fail(rec: &mut Option<Rec>, sink: &dyn Fn(RunEvent), e: String) {
    if let Some(r) = rec.as_mut() {
        close(&mut r.w, "failed", e.clone(), sink);
    }
    sink(RunEvent::Error(e))
}

/// Requests to a running (or finished) run.
pub enum RunRequest {
    Stop,
    /// Write the flow field; answered with [`RunEvent::Exported`].
    ExportVtk(PathBuf),
    /// New stopping criteria and reports, applied from the next chunk on. A finite-volume run that
    /// has ended gives the reports it did not know their values from the solution it keeps; it
    /// answers with [`RunEvent::Reports`], as it does while it goes.
    Criteria(ObjectList<StopCriterion>, ObjectList<Report>),
    /// What the reports of a finite-volume run are taken on now; sent before the reports.
    ReportsOn(Box<ReportsOn>),
    /// New scenes (update settings for the live pictures), applied from the next chunk on.
    Scenes(ObjectList<Scene>),
    /// A velocity picture of the current field, answered on `reply` (lattice Boltzmann runs;
    /// other solvers answer with the reason they have none).
    Slice { plane: Plane, scale: usize, reply: Sender<Result<Image, String>> },
    /// Write the flow field, answered on `reply`.
    Vtk { path: PathBuf, reply: Sender<Result<PathBuf, String>> },
    /// Cell size, dissipation rate and grid level per fluid cell (downloads the field).
    Resolution { reply: Sender<fluidcraft::refine::ResolutionFields> },
    /// A snapshot of every zone and field now (downloads the field from the GPU), answered on
    /// `reply`; also after the run has ended.
    Fields { reply: Sender<Result<Arc<FieldSet>, String>> },
    /// Go on with a run that has ended (finished or stopped), with the same solver and its
    /// solution in memory: STAR-CCM+'s Run and Step on a solution that exists. The run counts
    /// on from its last step and writes into the same result folder.
    More(Box<More>),
    /// The finite-volume numerics as they are now (Solver > Numerics), from the next iteration
    /// (a run in time: the next time step) on; other solvers ignore them.
    Numerics(fluidcraft_case::numerics::FvNumerics),
    /// How the case's residual plot scales the residuals now: a steady run's Residual limit
    /// reads them so from its next iteration, and the iteration table prints them so.
    Normalisation(Normalisation),
    /// Measure the mean wind at these points (m) from now on, over the last half of the run
    /// ([`crate::wind_points`]); it comes as [`RunEvent::Wind`] when the run ends.
    MeasureWind(Arc<Vec<[f64; 3]>>),
}

/// What reports are taken on besides the setup, as the case has it now: it may change while a run
/// goes, and after it.
#[derive(Clone, Debug)]
pub struct ReportsOn {
    pub derived_parts: ObjectList<fluidcraft_case::scene::DerivedPart>,
    pub field_functions: ObjectList<fluidcraft_case::scene::FieldFunction>,
    pub parameters: ObjectList<fluidcraft_case::params::Parameter>,
}

impl ReportsOn {
    pub fn of(case: &fluidcraft::case::Case) -> ReportsOn {
        ReportsOn { derived_parts: case.derived_parts.clone(), field_functions: case.field_functions.clone(), parameters: case.parameters.clone() }
    }

    /// `case`, the one a run was made from, with these. The parameters it has keep their values:
    /// the solution was made with them.
    pub fn in_run(self, case: &fluidcraft::case::Case) -> fluidcraft::case::Case {
        let mut c = case.clone();
        (c.derived_parts, c.field_functions) = (self.derived_parts, self.field_functions);
        c.parameters.0.extend(self.parameters.0.into_iter().filter(|p| case.parameters.find(&p.name).is_none()));
        c
    }
}

/// The requests to a run as its solver thread takes them. Those that come while the run still
/// makes its mesh are kept for the solver.
pub(crate) struct Requests {
    rx: Receiver<RunRequest>,
    kept: std::collections::VecDeque<RunRequest>,
}

impl Requests {
    pub(crate) fn new(rx: Receiver<RunRequest>) -> Requests {
        Requests { rx, kept: Default::default() }
    }

    /// Whether the run has been asked to stop, or its owner has let it go; keeps every request
    /// that has come, for [`Requests::try_recv`].
    pub(crate) fn stop_asked(&mut self) -> bool {
        loop {
            match self.rx.try_recv() {
                Ok(r) => self.kept.push_back(r),
                Err(TryRecvError::Disconnected) => return true,
                Err(TryRecvError::Empty) => return self.kept.iter().any(|r| matches!(r, RunRequest::Stop)),
            }
        }
    }

    /// The run is about to say that it has ended. A stop that came on its way there, such as while
    /// it wrote its files, has nothing left to stop, and the solution stays; one that comes after
    /// lets the run go.
    pub(crate) fn forget_stops(&mut self) {
        self.stop_asked();
        self.kept.retain(|r| !matches!(r, RunRequest::Stop));
    }

    /// Stop the run, as if it had been asked to.
    pub(crate) fn stop(&mut self) {
        self.kept.push_back(RunRequest::Stop);
    }

    pub(crate) fn try_recv(&mut self) -> Result<RunRequest, TryRecvError> {
        self.kept.pop_front().map_or_else(|| self.rx.try_recv(), Ok)
    }

    pub(crate) fn recv(&mut self) -> Result<RunRequest, std::sync::mpsc::RecvError> {
        self.kept.pop_front().map_or_else(|| self.rx.recv(), Ok)
    }
}

pub enum RunEvent {
    /// The run makes its mesh first; the job says how far it is. `Ready` follows when the mesh is
    /// made and the solver set up on it.
    Meshing(Arc<Job>),
    /// A case is set up and starts running. `precursor` marks the simplified run that
    /// initialises the full case; a second `Ready` follows when the full case starts. `from` is
    /// the step it starts at: 0, or the step of the restart file it goes on from.
    Ready {
        summary: String,
        device: String,
        total: Option<usize>,
        ctx: ReportContext,
        precursor: bool,
        from: usize,
    },
    /// What the run has of the run it goes on from, up to the step it starts at: its plots and values begin with those.
    Earlier(Arc<Earlier>),
    /// The sample is boxed: with its probe and surface-load slots it is much larger than the
    /// other events. `status`: how a finite-volume run goes (the lattice gives its speed in
    /// MLUPS instead).
    Sample { sample: Box<Sample>, mlups: f64, status: Option<StepStatus> },
    /// A finite-volume run has taken the case's reports as they are now ([`RunRequest::Criteria`]),
    /// and has these samples in place of those it gave ([`take_reports`]): the latest, with the
    /// values of the reports made or changed after the run, or all of them when a report is taken
    /// on something that has changed.
    Reports(Vec<Sample>),
    /// A lattice run is at `step`, on the way to its next sample.
    Steps {
        step: usize,
        mlups: f64,
    },
    /// The time step a finite-volume run in time picked for itself, with its rule and inputs:
    /// the session keeps it as the physics' automatic time step, so `value.explain` tells it.
    TimeStep(fluidcraft_case::Resolved<f64>),
    /// How much the flow still changes, per equation, in each normalisation a residual plot can
    /// show; falls as a steady flow converges.
    Residuals(ResidualRow),
    /// The step limit changed with the stopping criteria.
    Limit(Option<usize>),
    /// The stopping criteria met now (enabled, ending the run), by name, when that changes:
    /// the tree ticks them.
    Met(Vec<String>),
    /// Live pictures; a plane is `None` when it was not due.
    Slice { xy: Option<Image>, xz: Option<Image> },
    /// `stopped`: by the user. `reason`: what ended the run.
    Finished { stopped: bool, reason: String },
    /// A run that had ended goes on with its solution ([`RunRequest::More`]); `total`: its step
    /// limit now.
    Continued { total: Option<usize> },
    /// The samples, residuals and report histories of the run were cleared (`run.clear` with
    /// the fields kept): the plots start again. Sent by the session, not by the solver.
    HistoryCleared,
    Exported(Result<PathBuf, String>),
    Error(String),
    /// The one-click fix of the error that follows ([`fluidcraft_case::solver::SolverError::fix`]): a
    /// command on a setting of the case; Studio offers it as a button, `run.status` gives it.
    Fix(fluidcraft_case::issue::Fix),
    /// A line for the output window, e.g. the refinement boxes moved with the flow.
    Note(String),
    /// Where the Courant number was largest at the end of a stretch of a run in time.
    CourantSpot(fluidcraft_case::solver::CourantSpot),
    /// Where the flow at the end of a stretch of a steady run holds more energy than it can, when it
    /// does.
    EnergySpot(Option<fluidcraft_case::solver::EnergySpot>),
    /// Every zone and field, for the scenes ([`RunSpec::live_fields`]): when a scene is due and
    /// once at the end of the run.
    Fields(Arc<FieldSet>),
    /// The mean wind at the points of [`RunRequest::MeasureWind`], at the end of the run.
    Wind(Arc<WindMean>),
}

/// How a finite-volume run goes at a sample, for `run.status` and Studio's status bar.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize)]
pub struct StepStatus {
    /// Wall-clock seconds per step (an iteration of a steady run), over the last half second
    /// or so.
    pub seconds_per_step: f64,
    /// The time step, s (runs in time).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time_step: Option<f64>,
    /// The largest and the mean Courant number of the step (runs in time).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub courant_max: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub courant_mean: Option<f64>,
    /// The largest among the cells that limit a time step, where the solver tells them from the thin cells
    /// along walls, which the flow goes along.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub courant_away_from_walls: Option<f64>,
    /// The largest Courant number among the cells at the free surface (VOF runs in time).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub interface_courant: Option<f64>,
    /// Inner iterations the time step took (runs in time).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub inner_iterations: Option<usize>,
    /// The most inner iterations a time step may take (runs in time).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_inner_iterations: Option<usize>,
    /// The memory the run's process holds (resident), bytes, where the system tells it
    /// ([`fluidcraft_mesh::memory::held`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub memory_bytes: Option<u64>,
}

impl StepStatus {
    /// A steady run's status: its steps are iterations, with no time step.
    pub fn steady(&self) -> bool {
        self.time_step.is_none()
    }

    /// The largest Courant number of the cells that limit a time step: all of them where the solver does not tell them apart.
    pub fn limiting_courant(&self) -> Option<f64> {
        self.courant_away_from_walls.or(self.courant_max)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Plane {
    /// Mid-height plane: x (flow direction) horizontal, y vertical.
    Xy,
    /// Mid-span plane: x horizontal, z vertical.
    Xz,
}

/// Cores the runs of this process leave free: a job runner in the background leaves one so that
/// Studio stays responsive; a run in Studio itself uses them all.
static CORES_LEFT_FREE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Make the runs of this process leave `n` cores free when their CPU threads are automatic.
pub fn leave_cores_free(n: usize) {
    CORES_LEFT_FREE.store(n, std::sync::atomic::Ordering::Relaxed);
}

/// The CPU threads a finite-volume run of `spec` uses, as (the solver's value, cores to leave
/// free when it is automatic: one thread per performance core on a hybrid CPU, else all the cores
/// less those); None for the lattice solver, which keeps its own.
fn threads_of(spec: &RunSpec) -> Option<(Option<usize>, usize)> {
    let job = spec.fv.as_ref()?;
    Some((job.case.solver.numerics.threads.map(|n| n.max(1)), CORES_LEFT_FREE.load(std::sync::atomic::Ordering::Relaxed)))
}

/// The threads of this process's runs that may still be at work.
static THREADS: Mutex<Vec<std::thread::JoinHandle<()>>> = Mutex::new(vec![]);

/// How long a program that ends waits for its runs ([`wait_for_runs`]).
pub const LAST_STEP: Duration = Duration::from_secs(10);

/// Wait until every run of this process has ended and given its memory back, at most `limit`; false when one still goes on then.
/// A run whose [`RunHandle`] is gone stops after the step it is in. The last thing a program does before it ends: a graphics
/// driver is taken away while the program ends, and a run that gives the card its memory back at that moment crashes it. The
/// folder of a run that was under way says how it ended, too.
pub fn wait_for_runs(limit: Duration) -> bool {
    let until = Instant::now() + limit;
    let threads = std::mem::take(&mut *lock(&THREADS));
    while threads.iter().any(|t| !t.is_finished()) {
        if Instant::now() >= until {
            return false;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    // (a run keeps a fault of its own to itself, see [`spawn`])
    threads.into_iter().for_each(|t| drop(t.join()));
    true
}

/// Start a run on a new thread. `sink` gets every event, on the solver's threads. A fault of the
/// program in the run ends the run, which has failed then, and nothing else.
pub fn spawn(spec: RunSpec, sink: impl Fn(RunEvent) + Send + Sync + 'static) -> Sender<RunRequest> {
    let (tx, rx) = channel();
    // a finite-volume run works in a pool of its own, of the CPU threads it is set to use (and
    // does not take the cores of the rest of the program)
    let threads = threads_of(&spec);
    let thread = std::thread::Builder::new()
        .name("solver".into())
        .spawn(move || {
            let folder = spec.record.as_ref().and_then(|r| lock(&r.writer).as_ref().map(|w| w.dir.clone()));
            let whole = caught(|| on_its_threads(spec, threads, &sink, rx));
            if let Err(e) = whole {
                let why = format!(
                    "{e}. This run has ended; the rest of FluidCraft goes on, and what the run saved is kept. Please report it (Help > Report a problem in FluidCraft Studio)"
                );
                if let Some(Err(e)) = folder.map(|d| fluidcraft_case::results::end_failed(&d, &why)) {
                    sink(RunEvent::Note(format!("the run's folder could not be told that the run failed: {e}")));
                }
                sink(RunEvent::Error(why));
            }
        })
        .expect("spawn solver thread");
    let mut all = lock(&THREADS);
    all.retain(|t| !t.is_finished());
    all.push(thread);
    tx
}

/// [`run`] on the CPU threads the run is set to use ([`threads_of`]).
fn on_its_threads(spec: RunSpec, threads: Option<(Option<usize>, usize)>, sink: &(dyn Fn(RunEvent) + Sync), rx: Receiver<RunRequest>) {
    let mut rx = Requests::new(rx);
    // automatic threads: a mesh runs on fewer threads than the computer has (one below
    // 8,192 cells, 8 from 16,384: fluidcraft_fv::cores::threads_for_cells), where more
    // threads for every loop would cost more than they give
    let sized = match (&threads, spec.fv.as_ref()) {
        (Some((None, _)), Some(job)) => {
            crate::fv::cells_before_run(&job.case, job.part_box, sink, &mut rx).and_then(|n| fluidcraft_fv::cores::pool_for_cells_leaving(n, "solver", threads.map_or(0, |t| t.1)))
        }
        _ => None,
    };
    if let Some(pool) = sized {
        return pool.install(move || {
            crate::fv::SIZED_FOR_MESH.with(|c| c.set(true));
            run(spec, sink, rx)
        });
    }
    match threads.map(|(set, free)| fluidcraft_fv::cores::pool_leaving(set, "solver", free)) {
        Some(Ok(pool)) => pool.install(move || run(spec, sink, rx)),
        _ => run(spec, sink, rx),
    }
}

/// Try `f` on the GPU when asked; if that fails, on the CPU, keeping the GPU's error. The graphics
/// library reports what a driver refuses (too little memory on the card, say) as a fault.
fn with_fallback<T>(gpu: &mut bool, fallback: &mut Option<String>, f: impl Fn(bool) -> Result<T, String>) -> Result<T, String> {
    let r = if *gpu { caught(|| f(true)).unwrap_or_else(|e| Err(e.message)) } else { f(false) };
    match r {
        Err(e) if *gpu => {
            *gpu = false;
            *fallback = Some(e);
            f(false)
        }
        r => r,
    }
}

fn device_name(case: &TunnelCase, fallback: &Option<String>) -> String {
    match fallback {
        Some(e) => format!("{} (GPU not used: {e})", case.sim.device_name()),
        None => case.sim.device_name(),
    }
}

/// No step limit: run until another criterion or the user stops it.
const UNBOUNDED: usize = usize::MAX / 2;

/// Pixels per cell of the live pictures.
fn picture_scale(case: &TunnelCase) -> usize {
    (1200 / case.dims[0].max(1)).clamp(1, 8)
}

fn slice(case: &mut TunnelCase) -> RunEvent {
    let sc = picture_scale(case);
    RunEvent::Slice { xy: Some(case.speed_slice_xy(sc)), xz: Some(case.speed_slice_xz(sc)) }
}

/// When the live pictures are due: per plane, the update setting of the first scene showing it.
struct Schedule {
    planes: [Option<(SceneUpdate, usize, Instant)>; 2],
}

impl Schedule {
    fn new(scenes: &ObjectList<Scene>, live: bool, step: usize) -> Schedule {
        let first = |k: SceneKind| if live { scenes.iter().find(|s| s.kind == k).map(|s| (s.update, step, Instant::now())) } else { None };
        Schedule { planes: [first(SceneKind::VelocityHorizontal), first(SceneKind::VelocityVertical)] }
    }

    /// The most steps the next chunk from `step` may take so a step-timed picture falls on
    /// its last step.
    fn cap(&self, step: usize, dt: f64) -> Option<usize> {
        self.planes.iter().flatten().filter_map(|(u, last, _)| u.steps(dt).map(|n| (last + n).saturating_sub(step).max(1))).min()
    }

    /// The planes to picture at the end of a chunk ending at `end`; marks them as drawn.
    fn due(&mut self, end: usize, dt: f64) -> Planes {
        let mut d = [false; 2];
        for (k, p) in self.planes.iter_mut().enumerate() {
            if let Some((u, last, at)) = p {
                let now = match (u.steps(dt), u.wall()) {
                    (Some(n), _) => end >= *last + n,
                    (_, Some(w)) => at.elapsed().as_secs_f64() >= w,
                    _ => false,
                };
                if now {
                    (*last, *at, d[k]) = (end, Instant::now(), true);
                }
            }
        }
        Planes { xy: d[0], xz: d[1] }
    }
}

/// How much wall-clock time of collected chunks [`Throughput`] measures over.
const RATE_WINDOW: Duration = Duration::from_secs(2);

/// Steps per second of a run, from the chunks it collects, over the last [`RATE_WINDOW`].
/// One chunk alone is no measure: a chunk whose pictures take long to draw lets the next one
/// run on the GPU meanwhile, and that one then seems to take no time at all. That showed as
/// tens of thousands of MLUPS and made the next chunks so long that the run went quiet for
/// seconds.
#[derive(Default)]
struct Throughput {
    /// (when collected, steps) of the latest chunks; the first entry only marks where the
    /// window starts (at first the moment the first chunk was submitted, with no steps)
    chunks: std::collections::VecDeque<(Instant, usize)>,
}

impl Throughput {
    /// The first chunk is submitted at `at`.
    fn start(&mut self, at: Instant) {
        if self.chunks.is_empty() {
            self.chunks.push_back((at, 0));
        }
    }

    /// A chunk of `steps` was collected at `at`; returns the steps per second.
    fn add(&mut self, at: Instant, steps: usize) -> f64 {
        self.start(at);
        self.chunks.push_back((at, steps));
        while self.chunks.len() > 2 && at.duration_since(self.chunks[1].0) >= RATE_WINDOW {
            self.chunks.pop_front();
        }
        let span = at.duration_since(self.chunks[0].0).as_secs_f64();
        self.chunks.iter().skip(1).map(|c| c.1).sum::<usize>() as f64 / span.max(1e-3)
    }

    /// Whether the window spans [`RATE_WINDOW`]: the run has gone on long enough for its rate to
    /// say what this computer does (a shorter run is mostly warming up).
    fn settled(&self) -> bool {
        match (self.chunks.front(), self.chunks.back()) {
            (Some(a), Some(b)) => b.0.duration_since(a.0) >= RATE_WINDOW,
            _ => false,
        }
    }
}

/// The samples a lattice run takes while the flow crosses the tunnel once. They come at the same
/// steps on every computer, whatever its speed: how a case is averaged and when it has settled depend
/// on them.
const SAMPLES_PER_PASS: f64 = 200.0;

/// The samples a run of a known length has at least. A run much shorter than one crossing would be a
/// handful otherwise: too few to tell whether its reports have settled, which takes 10 samples in the
/// last fifth of the run.
const SAMPLES_OF_A_RUN: usize = 100;

/// As [`SAMPLES_OF_A_RUN`] in a run that measures the mean wind, which gusts and lulls are part of: 200 looks at it
/// in the half that counts.
const SAMPLES_OF_A_WIND: usize = 400;

/// Keeps two chunks queued on the solver, so the GPU always has the next one while the CPU
/// handles the last one's forces and pictures. The chunks follow the speed of the computer; the
/// samples they add up to do not ([`SAMPLES_PER_PASS`]).
struct Pump {
    chunk: usize,
    schedule: Schedule,
    scale: usize,
    /// steps per second, for MLUPS, the chunk length and the run-time estimate of later runs
    rate: Throughput,
    /// the step no chunk may go past yet ([`Rec::hold`])
    hold: usize,
    /// the sample under way: its means as far as it has come
    part: Option<Sample>,
    /// the speed at the last chunk, million cell updates a second
    mlups: f64,
    norm: Normaliser,
    /// how the case's residual plot scales the residuals: the iteration table prints them so
    read: Normalisation,
    /// regrids of the case already reported
    regrids: usize,
    fields: Option<LiveFields>,
    /// the residuals of the last chunk reported, for the run folder
    residuals: Option<ResidualRow>,
    /// the system reports of the run (cell count, step time, …), given a value at every sample
    system: ObjectList<Report>,
    began: Instant,
}

/// What a chunk brought ([`Pump::next`]): the step and time it ended at, and the sample when it was
/// the last of one.
struct Got {
    step: usize,
    time: f64,
    sample: Option<Sample>,
}

/// Live field snapshots of a lattice run: the scenes that time them and the last one sent.
struct LiveFields {
    scenes: ObjectList<Scene>,
    sent: Sent,
    /// Kinematic viscosity, for the reference values.
    nu: f64,
}

/// The iteration table of the output window, as STAR-CCM+ and Fluent print theirs: a row of
/// residuals about once a second (and the first one), under a header whenever the columns change.
#[derive(Default)]
pub struct IterationTable {
    at: Option<Instant>,
    columns: Vec<String>,
}

impl IterationTable {
    /// The lines a residual measurement adds to the table (none within a second of the last
    /// row): `steady` counts iterations, a run in time time steps and seconds.
    pub fn rows(&mut self, steady: bool, step: usize, time: f64, values: &[Residual]) -> Vec<String> {
        let now = Instant::now();
        if values.is_empty() || self.at.is_some_and(|t| now.duration_since(t) < Duration::from_secs(1)) {
            return vec![];
        }
        self.at = Some(now);
        let mut out = vec![];
        let columns: Vec<String> = values.iter().map(|r| r.field.clone()).collect();
        if columns != self.columns {
            let mut h = format!("{:>10}", if steady { "Iteration" } else { "Time step" });
            if !steady {
                h.push_str(&format!(" {:>11}", "Time (s)"));
            }
            for c in &columns {
                h.push_str(&format!(" {c:>11}"));
            }
            out.push(h);
            self.columns = columns;
        }
        let mut row = format!("{step:>10}");
        if !steady {
            row.push_str(&format!(" {time:>11.4e}"));
        }
        for r in values {
            row.push_str(&format!(" {:>11.4e}", r.value));
        }
        out.push(row);
        out
    }
}

/// The residuals of one iteration (a run in time: one time step) in each normalisation a residual
/// plot can show them in ([`Normalisation`]), and the one the run reads them in: the case's
/// residual plot's, in which a steady run's Residual limit checks them and the iteration table
/// prints them.
#[derive(Clone, Debug, PartialEq)]
pub struct ResidualRow {
    pub step: usize,
    /// Simulated time, s.
    pub time: f64,
    /// As the solver scales them ([`Normalisation::Solver`]).
    pub values: Vec<Residual>,
    /// Each divided by its largest value over the run's first 5 measurements
    /// ([`Normalisation::First5`]), in the order of `values`.
    pub first: Vec<f64>,
    /// As the solver measures them, not normalised ([`Normalisation::Off`]), in the order of
    /// `values`.
    pub off: Vec<f64>,
    /// The normalisation the run reads them in.
    pub read: Normalisation,
}

impl ResidualRow {
    /// A row of a finite-volume run: the solver measures its residuals scaled by the size of each
    /// equation's terms, which is how it scales them and all there is to show without
    /// normalising them (Off). `first` keeps the largest of the run's first 5 measurements.
    pub fn scaled(step: usize, time: f64, measured: Vec<Residual>, first: &mut Normaliser, read: Normalisation) -> ResidualRow {
        let off = measured.iter().map(|r| r.value).collect();
        let normalised = first.apply(measured.clone()).into_iter().map(|r| r.value).collect();
        ResidualRow { step, time, values: measured, first: normalised, off, read }
    }

    /// A row of a lattice Boltzmann run from its raw residuals (the root-mean-square change per
    /// step, in lattice units), which it scales by their largest of the first 5 measurements.
    pub fn lattice(step: usize, time: f64, raw: Vec<Residual>, first: &mut Normaliser, read: Normalisation) -> ResidualRow {
        let off = raw.iter().map(|r| r.value).collect();
        let values = first.apply(raw);
        let normalised = values.iter().map(|r| r.value).collect();
        ResidualRow { step, time, values, first: normalised, off, read }
    }

    /// The residual of equation `k` (in the order of `values`) as a plot normalised by `n` shows it.
    pub fn value(&self, k: usize, n: Normalisation) -> Option<f64> {
        match n {
            Normalisation::Solver => self.values.get(k).map(|r| r.value),
            Normalisation::First5 => self.first.get(k).copied(),
            Normalisation::Off => self.off.get(k).copied(),
        }
    }

    /// The residuals as a plot normalised by `n` shows them.
    pub fn shown(&self, n: Normalisation) -> Vec<Residual> {
        self.values.iter().enumerate().map(|(k, r)| Residual { field: r.field.clone(), value: self.value(k, n).unwrap_or(r.value) }).collect()
    }

    /// The residuals as the run reads them: as the case's residual plot shows them.
    pub fn read(&self) -> Vec<Residual> {
        self.shown(self.read)
    }

    /// The line of the run folder's `residuals.csv` this row is.
    pub fn line(&self) -> fluidcraft_case::results::ResidualLine {
        let at = |v: &[f64], k: usize| v.get(k).copied().unwrap_or(f64::NAN);
        let values = self.values.iter().enumerate().map(|(k, r)| (r.field.clone(), [r.value, at(&self.first, k), at(&self.off, k)])).collect();
        fluidcraft_case::results::ResidualLine { step: self.step as u64, time: self.time, values }
    }

    /// A row read back from a run folder's `residuals.csv`, read in `read` (the case's residual
    /// plot's normalisation).
    pub fn of_line(l: &fluidcraft_case::results::ResidualLine, read: Normalisation) -> ResidualRow {
        let values = l.values.iter().map(|(f, v)| Residual { field: f.clone(), value: v[0] }).collect();
        ResidualRow { step: l.step as usize, time: l.time, values, first: l.values.iter().map(|(_, v)| v[1]).collect(), off: l.values.iter().map(|(_, v)| v[2]).collect(), read }
    }
}

/// Scales residuals by their largest value among the first five measurements, the way
/// STAR-CCM+ and Fluent normalise theirs, so curves start near 1 and show orders of magnitude.
#[derive(Default)]
pub struct Normaliser {
    seen: usize,
    scale: Vec<(String, f64)>,
}

impl Normaliser {
    /// One that goes on from the run a restart file is in (`<run>/restart/<file>`): it knows
    /// that run's largest of its first 5 measurements (its `residuals.csv`), so a run continued
    /// from the file (`run.resume`) draws its normalised curves on where they were instead of
    /// starting again at about 1. New when that run kept no residuals.
    pub fn resumed(restart: &std::path::Path) -> Normaliser {
        let mut n = Normaliser::default();
        let earlier = fluidcraft_case::restart::run_of(restart).and_then(|d| fluidcraft_case::results::read_residuals(d).ok()).unwrap_or_default();
        for l in earlier.iter().take(5) {
            // as the solver measured them: what the run's own normaliser was given
            n.apply(l.values.iter().filter(|(_, v)| v[2].is_finite()).map(|(f, v)| Residual { field: f.clone(), value: v[2] }).collect());
        }
        n
    }

    pub fn apply(&mut self, raw: Vec<Residual>) -> Vec<Residual> {
        if self.seen < 5 {
            self.seen += 1;
            for r in &raw {
                match self.scale.iter_mut().find(|(f, _)| *f == r.field) {
                    Some((_, m)) => *m = m.max(r.value),
                    None => self.scale.push((r.field.clone(), r.value)),
                }
            }
        }
        raw.into_iter()
            .map(|r| {
                let m = self.scale.iter().find(|(f, _)| *f == r.field).map_or(0.0, |x| x.1);
                Residual { value: if m > 0.0 { r.value / m } else { r.value }, field: r.field }
            })
            .collect()
    }
}

impl Pump {
    /// `fields`: the kinematic viscosity, when live fields are wanted.
    fn new(case: &mut TunnelCase, scenes: &ObjectList<Scene>, live: bool, fields: Option<f64>) -> Pump {
        Pump::set_samples(case, SAMPLES_OF_A_RUN);
        let fields = fields.map(|nu| LiveFields { scenes: scenes.clone(), sent: Sent::now(case.step, case.step as f64 * case.dt), nu });
        Pump {
            chunk: 10,
            schedule: Schedule::new(scenes, live, case.step),
            scale: picture_scale(case),
            rate: Throughput::default(),
            hold: usize::MAX,
            part: None,
            mlups: 0.0,
            norm: Normaliser::default(),
            read: Normalisation::Solver,
            regrids: 0,
            fields,
            residuals: None,
            system: ObjectList::default(),
            began: Instant::now(),
        }
    }

    /// How many steps each sample of `case` is over: a run of a known length has `least` of them at least.
    fn set_samples(case: &mut TunnelCase, least: usize) {
        let steps = (case.pass_time() / case.dt / SAMPLES_PER_PASS).min(case.total_steps as f64 / least as f64);
        case.sample_every((steps.round() as usize).max(1));
    }

    /// The reports of the run changed: its system reports are those of `reports`.
    fn set_reports(&mut self, reports: &ObjectList<Report>) {
        self.system = ObjectList(reports.iter().filter(|r| matches!(r.kind, fluidcraft::case::ReportKind::System { .. })).cloned().collect());
    }

    /// New scenes time the pictures and live fields from now on.
    fn set_scenes(&mut self, scenes: &ObjectList<Scene>, live: bool, step: usize) {
        self.schedule = Schedule::new(scenes, live, step);
        if let Some(f) = self.fields.as_mut() {
            f.scenes = scenes.clone();
        }
    }

    /// Queue chunks (unless `drain`), then wait for the oldest and report what it brought. `None`
    /// when none was in flight.
    fn next(&mut self, case: &mut TunnelCase, sink: &dyn Fn(RunEvent), drain: bool) -> Option<Got> {
        if !drain {
            self.rate.start(Instant::now());
            while case.in_flight() < 2 && !case.done() {
                // a fan or a propeller looks at the flow again after so many steps
                let k = self.schedule.cap(case.step, case.dt).map_or(self.chunk, |c| c.min(self.chunk)).min(case.longest_chunk());
                let end = (case.step + k).min(case.total_steps).min(case.sample_end(case.step + 1)).min(self.hold);
                if end <= case.step || !case.ready() {
                    break;
                }
                let planes = self.schedule.due(end, case.dt);
                case.submit(end - case.step, planes);
            }
        }
        let before = case.collected_steps();
        let (sample, pics, res) = case.collect(self.scale)?;
        let (step, time) = (sample.step, sample.time);
        let per_s = self.rate.add(Instant::now(), step.saturating_sub(before));
        let mlups = case.cell_updates_per_step() as f64 * per_s / 1e6;
        // keep each chunk near 100 ms so requests are answered quickly and plots fill smoothly,
        // growing at most twofold at a time
        self.chunk = ((per_s * 0.1).round() as usize).clamp(1, (2 * self.chunk).max(10)).min(5000);
        // what this computer does, for the next run's time estimate (not while it warms up)
        if self.rate.settled() && !case.is_precursor {
            fluidcraft::preflight::record_throughput(case.sim.is_gpu(), case.sim.setup().collision, case.carries().weighs(), mlups);
        }
        if pics.xy.is_some() || pics.xz.is_some() {
            sink(RunEvent::Slice { xy: pics.xy, xz: pics.xz });
        }
        if let Some(f) = self.fields.as_mut().filter(|_| !drain) {
            let time = case.step as f64 * case.dt;
            if fields_due(&f.scenes, case.step, time, &f.sent, false) {
                sink(RunEvent::Fields(Arc::new(lbm_snapshot(case, f.nu))));
                f.sent = Sent::now(case.step, time);
            }
        }
        if let Some(raw) = res {
            let row = ResidualRow::lattice(sample.step, sample.time, raw, &mut self.norm, self.read);
            sink(RunEvent::Residuals(row.clone()));
            self.residuals = Some(row);
        }
        for line in case.regrid_lines(self.regrids) {
            sink(RunEvent::Note(line));
        }
        self.regrids = case.regrids.len();
        self.part = Some(sample);
        self.mlups = mlups;
        let sample = if case.sample_ends(step) { self.sample(case, sink) } else { None };
        if sample.is_none() {
            sink(RunEvent::Steps { step, mlups });
        }
        Some(Got { step, time, sample })
    }

    /// Report the sample under way as it is, if there is one: at its end, and where the run ends in
    /// the middle of it.
    fn sample(&mut self, case: &TunnelCase, sink: &dyn Fn(RunEvent)) -> Option<Sample> {
        let mut sample = self.part.take()?;
        let mlups = self.mlups;
        if !self.system.is_empty() {
            let per_s = mlups * 1e6 / case.cell_updates_per_step() as f64;
            let (per_step, elapsed) = (if per_s > 0.0 { 1.0 / per_s } else { f64::NAN }, self.began.elapsed().as_secs_f64());
            sample.surface_stats.extend(crate::surface_reports::system_values(&self.system, |q| {
                use fluidcraft::reports::SystemQuantity as Q;
                match q {
                    Q::CellCount => case.cell_updates_per_step() as f64,
                    Q::StepTime => per_step,
                    Q::ElapsedTime => elapsed,
                    Q::Memory => fluidcraft_mesh::memory::held().map_or(f64::NAN, |m| m as f64),
                    Q::Mlups => mlups,
                }
            }));
        }
        sink(RunEvent::Sample { sample: Box::new(sample.clone()), mlups, status: None });
        Some(sample)
    }
}

fn export(case: &mut TunnelCase, opts: &TunnelOpts, p: PathBuf) -> Result<PathBuf, String> {
    let us = opts.speed / case.u_lat;
    write_vtk(case.sim.state(), &p, us).map_err(|e| e.to_string())?;
    Ok(p)
}

/// Answer a request that does not change the run. Returns the request back when it does.
fn answer(case: &mut TunnelCase, opts: &TunnelOpts, r: RunRequest, sink: &dyn Fn(RunEvent)) -> Option<RunRequest> {
    match r {
        RunRequest::ExportVtk(p) => sink(RunEvent::Exported(export(case, opts, p))),
        RunRequest::Vtk { path, reply } => {
            let _ = reply.send(export(case, opts, path));
        }
        RunRequest::Resolution { reply } => {
            let _ = reply.send(case.resolution_fields());
        }
        RunRequest::Slice { plane, scale, reply } => {
            let sc = if scale == 0 { (1200 / case.dims[0].max(1)).clamp(1, 8) } else { scale.min(16) };
            let _ = reply.send(Ok(match plane {
                Plane::Xy => case.speed_slice_xy(sc),
                Plane::Xz => case.speed_slice_xz(sc),
            }));
        }
        RunRequest::Fields { reply } => {
            let _ = reply.send(Ok(Arc::new(lbm_snapshot(case, opts.nu))));
        }
        other => return Some(other),
    }
    None
}

/// Why reports on named surfaces will have no value, given the wall surfaces the solver gives
/// loads on (None: it gives no forces per surface).
pub(crate) fn surface_notes(reports: &ObjectList<fluidcraft::case::Report>, surfaces: Option<&[String]>) -> Vec<String> {
    fluidcraft::case::surface_load_notes(reports, surfaces)
}

/// Let a run read what `reports` ask for at points: the flow there, and what the fluid carries.
fn read_at_points(case: &mut TunnelCase, reports: &ObjectList<Report>) {
    case.set_probes(fluidcraft::case::probe_specs(reports));
    case.set_field_probes(fluidcraft::case::field_probes(&crate::surface_reports::normalised(reports)));
}

fn run(spec: RunSpec, sink: &dyn Fn(RunEvent), mut rx: Requests) {
    let RunSpec { opts, gpu, mut stopping, mut reports, live_slices, mut scenes, live_fields, record, fv, resume, earlier, surface_part, budget, normalisation } = spec;
    if let Some(job) = fv {
        let autosave = record.as_ref().map_or(AutosaveSettings::OFF, |r| r.autosave);
        let rec = record.and_then(|r| lock(&r.writer).take().map(|w| (w, r.save_fields)));
        return crate::fv::run_live(job, stopping, reports, live_fields.then_some(scenes), rec, sink, rx, crate::fv::Restart { autosave, resume, earlier, budget });
    }
    // the lattice runs in time: residual limits do not apply
    stopping = applicable(&stopping, RunKind::Lattice);
    let mut rec = record.and_then(|r| {
        let a = r.autosave;
        lock(&r.writer).take().map(|w| {
            let pictures = r.case.clone().map(|c| crate::hardcopy::Pictures::new(c, &w.dir, 0, 0.0));
            Rec {
                w,
                saves: FieldSaves::new(r.save_fields, 0, 0.0),
                nu: opts.nu,
                autosave: Autosave::new(a, 0),
                started: (fluidcraft::case::probe_specs(&reports), fluidcraft::case::surface_load_specs(&reports)),
                pictures,
            }
        })
    });
    // a continued run starts from its restart file, not from a simplified initialisation
    let mut resumed = match resume.as_deref().map(open_resume).transpose() {
        Ok(r) => r,
        Err(e) => return fail(&mut rec, sink, e),
    };
    let live_nu = live_fields.then_some(opts.nu);
    // (read once: a parametric part is rebuilt by SolidCraft each time)
    let specs = fluidcraft::case::surface_load_specs(&reports);
    let made = read_for_run(&opts, !specs.is_empty(), surface_part.as_ref().map(|(n, s)| (n.as_str(), &s[..])));
    let part = match made {
        Ok(p) => p,
        Err(e) => return fail(&mut rec, sink, e),
    };
    let named = !part.groups.is_empty();
    // a GPU that cannot be used (none found, or this build has no GPU support) falls back to
    // the CPU, and the device name says why
    let mut gpu = gpu;
    let mut fallback: Option<String> = None;
    // optional simplified run first; its field starts the full case
    let pre = match with_fallback(&mut gpu, &mut fallback, |g| if resumed.is_some() { Ok(None) } else { TunnelCase::precursor(part.clone().mesh(), &opts, g) }) {
        Ok(p) => p,
        Err(e) => return fail(&mut rec, sink, e),
    };
    let built = match pre {
        Some(mut pre) => {
            let ctx = pre.report_context();
            let device = device_name(&pre, &fallback);
            sink(RunEvent::Ready { summary: pre.summary(), device, total: Some(pre.total_steps), ctx, precursor: true, from: 0 });
            if drive_precursor(&mut pre, &opts, &mut rx, sink, live_slices, &scenes, live_nu) {
                sink(slice(&mut pre));
                if live_fields {
                    sink(RunEvent::Fields(Arc::new(lbm_snapshot(&mut pre, opts.nu))));
                }
                if let Some(r) = rec.as_mut() {
                    close(&mut r.w, "stopped", "stopped by the user while initialising".into(), sink);
                }
                rx.forget_stops();
                sink(RunEvent::Finished { stopped: true, reason: "stopped by the user".into() });
                return idle_initialising(&mut pre, &opts, &mut rx, sink);
            }
            TunnelCase::from_precursor(part.mesh(), &opts, gpu, pre)
        }
        None => with_fallback(&mut gpu, &mut fallback, |g| TunnelCase::new(part.clone().mesh(), &opts, g)),
    };
    let mut case = match built {
        Ok(c) => c,
        Err(e) => return fail(&mut rec, sink, e),
    };
    if let Some((info, r)) = resumed.as_mut() {
        let loaded = if r.has("restart/step") && r.str("run/solver").as_deref() == Ok("lbm") {
            r.scope("flow", |r| fluidcraft::lbm::read_state(&mut case, r))
        } else {
            Err(fluidcraft_case::CheckpointError::Mismatch("the restart file is not of a lattice Boltzmann run".into()))
        };
        if let Err(e) = loaded {
            return fail(&mut rec, sink, cannot_continue(&info.path, &e));
        }
        if let Some(r) = rec.as_mut() {
            r.w.manifest.resumed_from = Some(info.path.display().to_string());
            r.autosave = Autosave::new(r.autosave.settings, case.step as u64);
            r.saves = FieldSaves::new(r.saves.settings, case.step as u64, info.time);
        }
        sink(RunEvent::Note(format!("continued from {} at step {} (t = {:.4} s)", info.path.display(), info.step, info.time)));
    }
    if rec.as_ref().is_some_and(|r| r.autosave.settings.enabled()) && !fluidcraft::lbm::restartable(&case) {
        sink(RunEvent::Note("restart files are not saved for refined lattices yet: this run cannot be continued after a crash".into()));
    }
    let (dt, pass) = (case.dt, case.pass_time());
    // the lattice gives no values on boundary faces or derived parts
    let has = case.carries().at_points(case.means_from().is_some());
    let on_faces: Vec<String> = crate::surface_reports::normalised(&reports).iter().filter(|r| r.needs_finite_volume(&has)).map(|r| format!("\"{}\"", r.name)).collect();
    if !on_faces.is_empty() {
        let (need, they) = if on_faces.len() == 1 { ("needs", "it has") } else { ("need", "they have") };
        sink(RunEvent::Note(format!("{} {need} the finite-volume solver: the lattice Boltzmann solver gives no values on boundary faces and derived parts, no volume statistics, no probes of other fields than the velocity, the pressure and what the fluid carries (now and in the mean over time), and only the total force (not its pressure and shear shares or one per surface), so {they} none in this run", on_faces.join(", "))));
    }
    read_at_points(&mut case, &reports);
    case.set_surface_reports(specs);
    for w in &case.warnings {
        sink(RunEvent::Note(w.clone()));
    }
    if named {
        for n in surface_notes(&reports, Some(case.surface_names())) {
            sink(RunEvent::Note(n));
        }
        let (u, n) = case.unassigned_links();
        if u > 0 {
            sink(RunEvent::Note(format!("{u} of {n} wall links could not be placed on a named surface: their force is in the force on the whole part and in no surface's")));
        }
    }
    let rctx = case.report_context();
    // what the run found out about its zones and has said
    let mut zones_said: Vec<String> = vec![];
    // how far this stretch of the run goes: until the criteria say so, or a few steps (Step)
    let mut budget = budget;
    let mut from = case.step;
    let end = |budget: Budget, from: usize, stopping: &ObjectList<StopCriterion>| budget.end(from, if budget.criteria() { step_limit(stopping, dt, pass) } else { None });
    let limit = end(budget, from, &stopping);
    case.total_steps = limit.unwrap_or(UNBOUNDED);
    sink(RunEvent::Ready { summary: case.summary(), device: device_name(&case, &fallback), total: limit, ctx: rctx, precursor: false, from });
    if let Some(r) = rec.as_mut() {
        r.w.manifest.summary = case.summary();
        r.w.manifest.device = device_name(&case, &fallback);
        let m = r.w.write_manifest();
        written(&mut r.w, "run.json", m, sink);
    }

    // from when on the mean of the flow is, as the run has said it
    let mut mean_from = None;
    begin_means(&mut case, &stopping, &mut mean_from, sink);
    let mut pump = Pump::new(&mut case, &scenes, live_slices, live_nu);
    pump.set_reports(&reports);
    pump.read = normalisation;
    // a run continued from a restart file goes on with its earlier run's scales
    if let Some((info, _)) = resumed.as_ref() {
        pump.norm = Normaliser::resumed(&info.path);
    }
    // a run that goes on begins with the values of the one it goes on from
    let steps0 = case.step;
    let mut earlier = earlier.as_deref().cloned().map(|e| e.up_to(steps0)).unwrap_or_default();
    // (the restart file has the sample that was under way, which is given at its end)
    if !case.sample_ends(steps0) {
        earlier.samples.retain(|s| s.step < steps0);
    }
    let judged = earlier.judged();
    let mut samples: Vec<Sample> = earlier.samples.clone();
    if !samples.is_empty() {
        if let Some(r) = rec.as_mut() {
            earlier.write(&mut r.w, &r.started, false, sink);
            crate::surface_reports::rewrite_values(&mut r.w, &reports, &r.started, None, &samples, sink);
        }
        sink(RunEvent::Earlier(Arc::new(earlier)));
    }
    // told once that reports added to a run that started with none get their values from the next run
    let mut told = false;
    // wall-clock seconds the run went in its earlier stretches: a wall-clock limit counts them all
    let mut wall = 0.0;
    // the stopping criteria met at the latest check, for the tree's ticks
    let mut met: Vec<String> = vec![];
    loop {
        let started = Instant::now();
        // the criterion that ends the run, once one is met
        let mut ending: Option<String> = None;
        let (stopped, reason) = 'run: loop {
            loop {
                match rx.try_recv() {
                    Err(TryRecvError::Empty) => break,
                    Err(TryRecvError::Disconnected) => break 'run (true, "stopped by the user".to_string()),
                    Ok(r) => match answer(&mut case, &opts, r, sink) {
                        Some(RunRequest::Stop) => break 'run (true, "stopped by the user".to_string()),
                        Some(RunRequest::Criteria(s, r)) => {
                            let changed = r != reports;
                            (stopping, reports) = (applicable(&s, RunKind::Lattice), r);
                            if let Some(r) = rec.as_mut().filter(|_| changed) {
                                crate::surface_reports::rewrite_values(&mut r.w, &reports, &r.started, None, &samples, sink);
                            }
                            pump.set_reports(&reports);
                            read_at_points(&mut case, &reports);
                            let specs = fluidcraft::case::surface_load_specs(&reports);
                            if !specs.is_empty() && case.surface_names().is_empty() && !told {
                                told = true;
                                sink(RunEvent::Note("reports on named surfaces added while a run is going get their values from the next run".into()));
                            }
                            case.set_surface_reports(specs);
                            if ending.is_none() {
                                let limit = end(budget, from, &stopping);
                                case.total_steps = limit.unwrap_or(UNBOUNDED);
                                begin_means(&mut case, &stopping, &mut mean_from, sink);
                                sink(RunEvent::Limit(limit));
                            }
                        }
                        Some(RunRequest::Scenes(s)) => {
                            scenes = s;
                            pump.set_scenes(&scenes, live_slices, case.step);
                            if let Some(p) = rec.as_mut().and_then(|r| r.pictures.as_mut()) {
                                p.set_scenes(&scenes, case.step as u64, case.step as f64 * case.dt);
                            }
                        }
                        Some(RunRequest::Normalisation(n)) => pump.read = n,
                        Some(RunRequest::MeasureWind(points)) => {
                            case.measure_wind(points);
                            Pump::set_samples(&mut case, SAMPLES_OF_A_WIND);
                        }
                        _ => {}
                    },
                }
            }
            // criteria are checked before each chunk, so changed ones take effect right away
            // (what the run it goes on from came to ends no run before its first sample)
            if let Some(last) = samples.last().filter(|s| budget.criteria() && ending.is_none() && s.step > steps0) {
                let wall = wall + started.elapsed().as_secs_f64();
                let since = samples.get(judged..).unwrap_or_default();
                let p =
                    StopProgress { step: last.step, time: last.time, wall, dt, dt_varies: false, pass_time: pass, samples: since, reports: &reports, ctx: rctx, residuals: &[] };
                let now = fluidcraft::case::met_now(&stopping, &p);
                if now != met {
                    sink(RunEvent::Met(now.clone()));
                    met = now;
                }
                if let Some(r) = should_stop(&stopping, &p) {
                    // some of the next sample is under way, more of it on a fast computer than on a
                    // slow one: the run ends with that sample, at the same step on both
                    case.total_steps = case.total_steps.min(case.sample_end(case.step));
                    ending = Some(r);
                }
            }
            if case.done() && case.in_flight() == 0 {
                // the last sample as far as it has come, so the criterion that set the limit is seen to be met
                if let Some(s) = pump.sample(&case, sink) {
                    let got = Got { step: s.step, time: s.time, sample: Some(s) };
                    if !keep(got, &mut pump, &mut case, &mut samples, &mut rec, &reports, sink) {
                        return;
                    }
                    continue;
                }
                let own = budget.end(from, None).is_some_and(|e| case.step >= e);
                break (false, ending.unwrap_or_else(|| if own { budget.reason("step") } else { "step limit".into() }));
            }
            pump.hold = rec.as_ref().map_or(usize::MAX, |r| r.hold(&case));
            if let Some(got) = pump.next(&mut case, sink, false) {
                if !keep(got, &mut pump, &mut case, &mut samples, &mut rec, &reports, sink) {
                    return;
                }
            }
        };
        // what is still queued finishes, and the sample under way is reported as far as it has
        // come, so the samples match the final field
        while let Some(got) = pump.next(&mut case, sink, true) {
            if !keep(got, &mut pump, &mut case, &mut samples, &mut rec, &reports, sink) {
                return;
            }
        }
        if let Some(s) = pump.sample(&case, sink) {
            let got = Got { step: s.step, time: s.time, sample: Some(s) };
            if !keep(got, &mut pump, &mut case, &mut samples, &mut rec, &reports, sink) {
                return;
            }
        }
        wall += started.elapsed().as_secs_f64();
        // what the physics zones did: pressure drops, thrust and torque, a fan beyond its curve
        for n in case.zones().lines() {
            sink(RunEvent::Note(n));
        }
        for n in case.zones().warnings().into_iter().filter(|w| !zones_said.contains(w)).collect::<Vec<_>>() {
            zones_said.push(n.clone());
            sink(RunEvent::Note(n));
        }
        if live_slices {
            sink(slice(&mut case));
        }
        if let Some(w) = case.mean_wind(crate::wind_points::LAST) {
            sink(RunEvent::Wind(Arc::new(w)));
        }
        // the final fields, for the scenes, the solution history and the advisor's checks of the
        // finished run, with a window or without one (an agent's headless session has no live
        // scenes, and its advice after the run needs them too)
        let last = Arc::new(lbm_snapshot(&mut case, opts.nu));
        sink(RunEvent::Fields(last.clone()));
        let last = Some(last);
        if let Some(r) = rec.as_mut() {
            // the last state is always kept: it is what the results show and what a restart needs
            r.save(&mut case, last.as_deref(), true, sink);
            if r.autosave.settings.enabled() {
                r.restart(&mut case, sink);
            }
            if let Some(p) = r.pictures.as_mut() {
                p.flush(&mut r.w, sink);
            }
            close(&mut r.w, if stopped { "stopped" } else { "finished" }, reason.clone(), sink);
        }
        rx.forget_stops();
        sink(RunEvent::Finished { stopped, reason });
        // the solution stays for pictures and exports, and to go on with; a criterion that is met
        // already keeps it where it is
        let (next, reply) = loop {
            let Some(More { budget, stopping: st, reports: re, scenes: sc, normalisation: no, reply, .. }) = idle(&mut case, &opts, &mut rx, sink) else { return };
            let changed = re != reports;
            (stopping, reports, scenes, pump.read) = (applicable(&st, RunKind::Lattice), re, sc, no);
            if let Some(r) = rec.as_mut().filter(|_| changed) {
                crate::surface_reports::rewrite_values(&mut r.w, &reports, &r.started, None, &samples, sink);
            }
            pump.set_reports(&reports);
            read_at_points(&mut case, &reports);
            case.set_surface_reports(fluidcraft::case::surface_load_specs(&reports));
            pump.set_scenes(&scenes, live_slices, case.step);
            if let Some(p) = rec.as_mut().and_then(|r| r.pictures.as_mut()) {
                p.set_scenes(&scenes, case.step as u64, case.step as f64 * case.dt);
            }
            if let Some(last) = samples.last().filter(|_| budget.criteria()) {
                let since = samples.get(judged..).unwrap_or_default();
                let p =
                    StopProgress { step: last.step, time: last.time, wall, dt, dt_varies: false, pass_time: pass, samples: since, reports: &reports, ctx: rctx, residuals: &[] };
                if let Some(r) = should_stop(&stopping, &p) {
                    let _ = reply.send(Err(met_already(&r)));
                    continue;
                }
            }
            break (budget, reply);
        };
        (budget, from) = (next, case.step);
        let limit = end(budget, from, &stopping);
        reopen(rec.as_mut().map(|r| &mut r.w), sink);
        case.total_steps = limit.unwrap_or(UNBOUNDED);
        begin_means(&mut case, &stopping, &mut mean_from, sink);
        // the speed is measured afresh: the pause is not part of it
        pump.rate = Throughput::default();
        sink(RunEvent::Continued { total: limit });
        let _ = reply.send(Ok(limit));
    }
}

/// The mean of the flow begins where it would in the whole run that `stopping` ends, also when only a few steps of it are asked for. `said`
/// is from when on it is as the run has said it already.
fn begin_means(case: &mut TunnelCase, stopping: &ObjectList<StopCriterion>, said: &mut Option<f64>, sink: &dyn Fn(RunEvent)) {
    case.run_until(step_limit(stopping, case.dt, case.pass_time()));
    let from = case.means_from();
    if let Some(from) = from.filter(|_| from != *said) {
        sink(RunEvent::Note(format!("the mean of the flow over time is from {from:.4} s on")));
    }
    *said = from;
}

/// Keep what a chunk of the full run brought: the sample, with its row and residuals in the run's
/// folder, and what is due to be saved there. False when the lattice has blown up: the run has
/// failed then.
fn keep(got: Got, pump: &mut Pump, case: &mut TunnelCase, samples: &mut Vec<Sample>, rec: &mut Option<Rec>, reports: &ObjectList<Report>, sink: &dyn Fn(RunEvent)) -> bool {
    if let Some(s) = got.sample {
        if s.diverged() {
            sink(RunEvent::Fix(diverged_fix()));
            fail(rec, sink, diverged(&s));
            return false;
        }
        if let Some(r) = rec.as_mut() {
            r.sample(&s, reports, sink);
            r.residuals(pump.residuals.take(), sink);
        }
        samples.push(s);
    }
    if let Some(r) = rec.as_mut() {
        r.state(case, got.step, got.time, sink);
    }
    true
}

/// The run's result folder is written to again: a run that had ended goes on.
pub(crate) fn reopen(w: Option<&mut RunWriter>, sink: &dyn Fn(RunEvent)) {
    if let Some(w) = w {
        w.manifest.state = "running".into();
        w.manifest.reason = None;
        w.manifest.finished_ms = None;
        let r = w.write_manifest();
        written(w, "run.json", r, sink);
    }
}

/// Keep the final state for pictures and exports until the owner drops the run (`None`) or
/// asks it to go on ([`RunRequest::More`]).
fn idle(case: &mut TunnelCase, opts: &TunnelOpts, rx: &mut Requests, sink: &dyn Fn(RunEvent)) -> Option<More> {
    while let Ok(r) = rx.recv() {
        match answer(case, opts, r, sink) {
            Some(RunRequest::Stop) => break,
            Some(RunRequest::More(m)) => return Some(*m),
            _ => {}
        }
    }
    None
}

/// Keep the final state of a run that was stopped while it initialised: it cannot go on.
fn idle_initialising(case: &mut TunnelCase, opts: &TunnelOpts, rx: &mut Requests, sink: &dyn Fn(RunEvent)) {
    while let Some(m) = idle(case, opts, rx, sink) {
        let _ = m.reply.send(Err("the run was stopped while it initialised its flow field: start it again (run.start)".into()));
    }
}

/// Run the simplified initialisation to its end, or until it is stopped (returns true).
/// `live_nu`: the kinematic viscosity, when live fields are wanted.
fn drive_precursor(
    case: &mut TunnelCase,
    opts: &TunnelOpts,
    rx: &mut Requests,
    sink: &dyn Fn(RunEvent),
    live_slices: bool,
    scenes: &ObjectList<Scene>,
    live_nu: Option<f64>,
) -> bool {
    let mut pump = Pump::new(case, scenes, live_slices, live_nu);
    // the full run's to answer
    let mut later = vec![];
    let stopped = 'run: loop {
        loop {
            match rx.try_recv() {
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => break 'run true,
                Ok(r) => match answer(case, opts, r, sink) {
                    Some(RunRequest::Stop) => break 'run true,
                    Some(RunRequest::Scenes(s)) => pump.set_scenes(&s, live_slices, case.step),
                    Some(r @ RunRequest::MeasureWind(_)) => later.push(r),
                    _ => {}
                },
            }
        }
        if case.done() && case.in_flight() == 0 {
            break false;
        }
        pump.next(case, sink, false);
    };
    while pump.next(case, sink, true).is_some() {}
    rx.kept.extend(later);
    pump.sample(case, sink);
    stopped
}

// ---------------------------------------------------------------- the session's view of a run

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RunState {
    /// Reading the part, building the grid and wall distances.
    Starting,
    /// Running the simplified model that initialises the flow field.
    Initialising,
    Running,
    /// Ended by a stopping criterion (see `reason`).
    Finished,
    /// Stopped on request.
    Stopped,
    Failed,
}

impl RunState {
    pub fn active(self) -> bool {
        matches!(self, RunState::Starting | RunState::Initialising | RunState::Running)
    }
}

/// What a run has done so far, kept from its events.
pub struct Progress {
    /// The stopping criteria met at the latest check, by name ([`RunEvent::Met`]).
    pub met: Vec<String>,
    /// The run's output as the Output window shows it: its notes, how it ended, and the
    /// iteration table ([`IterationTable`]); `run.log` gives it.
    pub log: Vec<String>,
    table: IterationTable,
    pub state: RunState,
    /// The job making the run's mesh, while the run is at that ([`RunEvent::Meshing`]).
    pub meshing: Option<Arc<Job>>,
    pub reason: Option<String>,
    pub error: Option<String>,
    /// The fix of the error, when the solver names one: a command to run, then run again.
    pub error_fix: Option<fluidcraft_case::issue::Fix>,
    pub summary: String,
    pub device: String,
    /// Step limit of the current phase, when the criteria give one.
    pub total_steps: Option<usize>,
    pub step: usize,
    /// The step the current stretch of the run started at: 0, or the step it went on from, of a
    /// run that had ended ([`RunEvent::Continued`]) or of a restart file.
    pub first_step: usize,
    pub mlups: f64,
    /// How a finite-volume run goes, at its latest sample.
    pub status: Option<StepStatus>,
    /// Time steps of the run that took the most inner iterations they may, and time steps in
    /// all (runs in time).
    pub inner_at_max: (usize, usize),
    /// The largest flow and free-surface Courant numbers any step of the run had.
    pub courant_peak: (f64, f64),
    /// Where the Courant number was largest at the end of the latest stretch.
    pub courant_spot: Option<fluidcraft_case::solver::CourantSpot>,
    /// Where the flow at the end of the latest stretch is wrong: it holds more energy there than it can.
    pub energy_spot: Option<fluidcraft_case::solver::EnergySpot>,
    /// The time step the run picked for itself ([`RunEvent::TimeStep`]).
    pub time_step: Option<fluidcraft_case::Resolved<f64>>,
    pub ctx: Option<ReportContext>,
    /// Samples of the full run (the initialisation's are not kept).
    pub samples: Vec<Sample>,
    /// Residuals of the full run, in each normalisation a residual plot can show.
    pub residuals: Vec<ResidualRow>,
    pub started: Instant,
    /// Wall-clock seconds since the current phase started.
    pub elapsed_s: f64,
    /// Bumped on every event, for waiting.
    pub seq: u64,
    /// Lines for the output window ([`RunEvent::Note`]), oldest first.
    pub notes: Vec<String>,
    /// The latest live snapshot of every zone and field ([`RunEvent::Fields`]).
    pub fields: Option<Arc<FieldSet>>,
    /// The mean wind at the points the run was asked to measure it at ([`RunEvent::Wind`]).
    pub wind: Option<Arc<WindMean>>,
    /// How many times a finite-volume run was given the case's reports, and how many times it has
    /// taken them ([`RunEvent::Reports`]).
    pub reports_given: usize,
    pub reports_taken: usize,
}

/// Put the samples a run has `changed` in their place among `samples` ([`RunEvent::Reports`]).
pub fn take_reports(samples: &mut [Sample], changed: Vec<Sample>) {
    for s in changed {
        if let Ok(i) = samples.binary_search_by_key(&s.step, |x| x.step) {
            samples[i] = s;
        }
    }
}

impl Progress {
    /// The run has ended with its solution in memory: see [`RunHandle::can_go_on`].
    pub fn can_go_on(&self) -> bool {
        matches!(self.state, RunState::Finished | RunState::Stopped) && self.ctx.is_some() && self.error.is_none()
    }
}

/// Forget what the plots and monitors of a run show: its samples, residuals and the time steps
/// that ran out of inner iterations.
fn clear_history(p: &mut Progress) {
    p.samples.clear();
    p.residuals.clear();
    p.inner_at_max = (0, 0);
    p.courant_peak = (0.0, 0.0);
    p.courant_spot = None;
}

type Shared = Arc<(Mutex<Progress>, Condvar)>;

/// Gets every event of a run, on the solver thread.
pub type EventTap = Arc<dyn Fn(RunEvent) + Send + Sync>;

/// A run started by a [`crate::Session`].
pub struct RunHandle {
    shared: Shared,
    tx: Sender<RunRequest>,
    /// Where the run's events go: its progress, the tap, the notification.
    sink: EventTap,
    pub spec: RunSpec,
    /// Values of the reports that need no run (frontal areas), on the part the run takes.
    statics: Statics,
}

/// The values of `spec`'s reports that need no run (frontal areas), on the part the run takes:
/// none without one (a finite-volume run of a mesh file).
fn static_values(spec: &RunSpec) -> Statics {
    if spec.reports.iter().all(|r| r.needs_run()) || spec.fv.as_ref().is_some_and(|j| j.part_box.is_none()) {
        return Statics::default();
    }
    let plain = spec.surface_part.as_ref().map(|(n, s)| (n.as_str(), s.as_slice()));
    let values = fluidcraft::reference::part_geometry(&spec.opts, plain).map(|g| fluidcraft::reference::static_values(&spec.reports, &g)).unwrap_or_default();
    Statics::of(values.iter().map(|(n, v)| (n.as_str(), *v)))
}

impl RunHandle {
    /// Start a run. `notify` is called after every event; `tap`, when given, gets each event
    /// after the progress is updated (Studio turns them into UI updates).
    pub fn start(mut spec: RunSpec, notify: Arc<dyn Fn() + Send + Sync>, tap: Option<EventTap>) -> RunHandle {
        // the reports that need no run are worked out once: the run's coefficients take their
        // reference areas from them, and every context the run reports carries them
        let statics = static_values(&spec);
        spec.reports = reports_for_run(&spec.reports, &statics);
        let shared: Shared = Arc::new((
            Mutex::new(Progress {
                met: vec![],
                log: vec![],
                table: IterationTable::default(),
                state: RunState::Starting,
                meshing: None,
                reason: None,
                error: None,
                error_fix: None,
                summary: String::new(),
                device: String::new(),
                total_steps: None,
                step: 0,
                first_step: 0,
                mlups: 0.0,
                status: None,
                inner_at_max: (0, 0),
                courant_peak: (0.0, 0.0),
                courant_spot: None,
                energy_spot: None,
                time_step: None,
                ctx: None,
                samples: vec![],
                residuals: vec![],
                started: Instant::now(),
                elapsed_s: 0.0,
                seq: 0,
                notes: vec![],
                fields: None,
                wind: None,
                reports_given: 0,
                reports_taken: 0,
            }),
            Condvar::new(),
        ));
        let sh = shared.clone();
        let sink: EventTap = Arc::new(move |e| {
            let e = match e {
                RunEvent::Ready { summary, device, total, ctx, precursor, from } => {
                    RunEvent::Ready { summary, device, total, ctx: ReportContext { statics, ..ctx }, precursor, from }
                }
                e => e,
            };
            {
                let mut p = lock(&sh.0);
                let e = &e;
                p.seq += 1;
                p.elapsed_s = p.started.elapsed().as_secs_f64();
                match e {
                    RunEvent::Meshing(job) => p.meshing = Some(job.clone()),
                    RunEvent::Ready { summary, device, total, ctx, precursor, from } => {
                        p.meshing = None;
                        p.state = if *precursor { RunState::Initialising } else { RunState::Running };
                        p.summary = summary.clone();
                        p.device = device.clone();
                        p.total_steps = *total;
                        p.step = *from;
                        p.first_step = *from;
                        p.mlups = 0.0;
                        p.status = None;
                        p.inner_at_max = (0, 0);
                        p.courant_peak = (0.0, 0.0);
                        p.courant_spot = None;
                        p.energy_spot = None;
                        p.started = Instant::now();
                        p.elapsed_s = 0.0;
                        if !precursor {
                            p.ctx = Some(*ctx);
                        }
                    }
                    RunEvent::Sample { sample, mlups, status } => {
                        p.step = sample.step;
                        p.mlups = *mlups;
                        p.status = *status;
                        if p.state == RunState::Running {
                            if let Some(st) = status {
                                p.courant_peak = (
                                    p.courant_peak.0.max(st.limiting_courant().filter(|c| c.is_finite()).unwrap_or(0.0)),
                                    p.courant_peak.1.max(st.interface_courant.unwrap_or(0.0)),
                                );
                            }
                            p.samples.push((**sample).clone());
                            if let Some((n, max)) = status.and_then(|s| s.inner_iterations.zip(s.max_inner_iterations)) {
                                p.inner_at_max = (p.inner_at_max.0 + usize::from(n >= max), p.inner_at_max.1 + 1);
                            }
                        }
                    }
                    RunEvent::Earlier(e) => (p.samples, p.residuals) = (e.samples.clone(), e.residuals.clone()),
                    RunEvent::Reports(changed) => {
                        take_reports(&mut p.samples, changed.clone());
                        p.reports_taken += 1;
                    }
                    RunEvent::Steps { step, mlups } => (p.step, p.mlups) = (*step, *mlups),
                    RunEvent::TimeStep(r) => p.time_step = Some(r.clone()),
                    RunEvent::Residuals(row) => {
                        if p.state == RunState::Running {
                            // the table prints them as the case's residual plot shows them
                            let steady = p.status.is_none_or(|s| s.steady());
                            let rows = p.table.rows(steady, row.step, row.time, &row.read());
                            p.log.extend(rows);
                            p.residuals.push(row.clone());
                        }
                    }
                    RunEvent::Limit(l) => p.total_steps = *l,
                    RunEvent::Met(m) => p.met = m.clone(),
                    RunEvent::Finished { stopped, reason } => {
                        p.meshing = None;
                        p.state = if *stopped { RunState::Stopped } else { RunState::Finished };
                        p.reason = Some(reason.clone());
                        let line = format!("{} at step {}: {reason}", if *stopped { "stopped" } else { "finished" }, p.step);
                        p.log.push(line);
                    }
                    RunEvent::Continued { total } => {
                        p.state = RunState::Running;
                        p.reason = None;
                        p.total_steps = *total;
                        p.first_step = p.step;
                        p.started = Instant::now();
                        p.elapsed_s = 0.0;
                    }
                    RunEvent::HistoryCleared => clear_history(&mut p),
                    RunEvent::Fix(f) => p.error_fix = Some(f.clone()),
                    RunEvent::Error(e) => {
                        p.meshing = None;
                        p.state = RunState::Failed;
                        p.error = Some(e.clone());
                        p.log.push(format!("failed: {e}"));
                    }
                    RunEvent::Note(n) => {
                        p.notes.push(n.clone());
                        p.log.push(n.clone());
                    }
                    RunEvent::Fields(f) => p.fields = Some(f.clone()),
                    RunEvent::Wind(w) => p.wind = Some(w.clone()),
                    RunEvent::CourantSpot(c) => p.courant_spot = Some(c.clone()),
                    RunEvent::EnergySpot(e) => p.energy_spot = e.clone(),
                    RunEvent::Slice { .. } | RunEvent::Exported(_) => {}
                }
            }
            sh.1.notify_all();
            if let Some(t) = &tap {
                t(e);
            }
            notify();
        });
        let s = sink.clone();
        let tx = spawn(spec.clone(), move |e| s(e));
        RunHandle { shared, tx, sink, spec, statics }
    }

    pub fn progress<T>(&self, f: impl FnOnce(&Progress) -> T) -> T {
        f(&lock(&self.shared.0))
    }

    /// A handle to wait on this run without holding the session.
    pub fn watch(&self) -> RunWatch {
        RunWatch(self.shared.clone())
    }

    pub fn request(&self, r: RunRequest) {
        let r = match r {
            // the coefficients take their reference areas from the part, as at the start
            RunRequest::Criteria(s, reports) => RunRequest::Criteria(s, reports_for_run(&reports, &self.statics)),
            r => r,
        };
        let answers = self.spec.fv.is_some() && matches!(r, RunRequest::Criteria(..));
        if self.tx.send(r).is_ok() && answers {
            lock(&self.shared.0).reports_given += 1;
        }
    }

    /// Wait until a run that has ended has given the reports made or changed since their values
    /// ([`RunRequest::Criteria`]): a moment, as a rule.
    pub fn await_reports(&self) {
        let waits = |p: &mut Progress| p.can_go_on() && p.reports_taken < p.reports_given;
        drop(self.shared.1.wait_timeout_while(lock(&self.shared.0), Duration::from_secs(60), waits));
    }

    /// Whether the run has ended with its solution still in memory, so it can go on
    /// ([`RunHandle::more`]): it finished or was stopped after it had started (not while it set
    /// up or initialised), and did not fail.
    pub fn can_go_on(&self) -> bool {
        self.progress(Progress::can_go_on)
    }

    /// Forget the samples, residuals and report histories the run has shown (its plots start
    /// again); the solution and the result folder stay.
    pub fn clear_history(&self) {
        (self.sink)(RunEvent::HistoryCleared);
    }

    /// Go on with the run's solution after it has ended, as far as `budget` says, with the
    /// case's stopping criteria, reports and scenes as they are now. Returns the step limit of
    /// the new stretch; refused when the run cannot go on or a stopping criterion is met already.
    pub fn more(
        &self,
        budget: Budget,
        stopping: ObjectList<StopCriterion>,
        reports: ObjectList<Report>,
        scenes: ObjectList<Scene>,
        numerics: fluidcraft_case::numerics::FvNumerics,
        normalisation: Normalisation,
    ) -> Result<Option<usize>, String> {
        if self.progress(|p| p.state.active()) {
            return Err("the run is still going".into());
        }
        if !self.can_go_on() {
            return Err("the run has no solution to go on with (it failed, or was stopped before it started): start a new run (run.start)".into());
        }
        // the coefficients take their reference areas from the part, as at the start
        let reports = reports_for_run(&reports, &self.statics);
        let (reply, rx) = channel();
        self.tx.send(RunRequest::More(Box::new(More { budget, stopping, reports, scenes, numerics, normalisation, reply }))).map_err(|_| "the run's solution is gone: start a new run (run.start)".to_string())?;
        // the solver thread waits for requests once a run has ended, so the answer comes at once
        rx.recv_timeout(Duration::from_secs(120)).map_err(|_| "the run did not answer: start a new run (run.start)".to_string())?
    }

    /// A velocity-magnitude picture of the current flow.
    pub fn slice(&self, plane: Plane, scale: usize) -> Result<Image, String> {
        let (reply, rx) = channel();
        self.tx.send(RunRequest::Slice { plane, scale, reply }).map_err(|_| "the run has ended".to_string())?;
        rx.recv_timeout(Duration::from_secs(120)).map_err(|_| "no flow field: the run failed or is still setting up".to_string())?
    }

    /// Ask for a snapshot of every zone and field without waiting: the answer comes on the
    /// returned channel when the solver gets to it (between chunks of about 100 ms while it
    /// runs, at once after it has ended).
    pub fn request_fields(&self) -> Result<Receiver<Result<Arc<FieldSet>, String>>, String> {
        let (reply, rx) = channel();
        self.tx.send(RunRequest::Fields { reply }).map_err(|_| "the run has ended and its fields are gone".to_string())?;
        Ok(rx)
    }

    /// A snapshot of every zone and field now, waiting for it (a large GPU grid takes a moment
    /// to download).
    pub fn fields(&self) -> Result<Arc<FieldSet>, String> {
        match self.progress(|p| p.state) {
            RunState::Starting => return Err("the run is still setting up: there are no fields yet".into()),
            RunState::Failed => return Err("the run failed: there are no fields".into()),
            _ => {}
        }
        self.request_fields()?.recv_timeout(Duration::from_secs(300)).map_err(|_| "no fields: the run failed or is still setting up".to_string())?
    }

    /// The resolution fields of the current flow (for the report; downloads the whole field).
    pub fn resolution_fields(&self) -> Result<fluidcraft::refine::ResolutionFields, String> {
        let (reply, rx) = channel();
        self.tx.send(RunRequest::Resolution { reply }).map_err(|_| "the run has ended".to_string())?;
        rx.recv_timeout(Duration::from_secs(300)).map_err(|_| "no flow field: the run failed or is still setting up".to_string())
    }

    pub fn export_vtk(&self, path: PathBuf) -> Result<PathBuf, String> {
        let (reply, rx) = channel();
        self.tx.send(RunRequest::Vtk { path, reply }).map_err(|_| "the run has ended".to_string())?;
        rx.recv_timeout(Duration::from_secs(600)).map_err(|_| "no flow field: the run failed or is still setting up".to_string())?
    }
}

impl Drop for RunHandle {
    fn drop(&mut self) {
        let _ = self.tx.send(RunRequest::Stop);
    }
}

/// Waits for a run's progress from another thread, without borrowing the session.
#[derive(Clone)]
pub struct RunWatch(Shared);

impl RunWatch {
    pub fn seq(&self) -> u64 {
        lock(&self.0 .0).seq
    }

    pub fn active(&self) -> bool {
        lock(&self.0 .0).state.active()
    }

    pub fn progress<T>(&self, f: impl FnOnce(&Progress) -> T) -> T {
        f(&lock(&self.0 .0))
    }

    /// Wait until the run has a new event after `seen` (a `seq`) or has ended, at most
    /// `timeout`.
    pub fn wait_change(&self, timeout: Duration, seen: u64) {
        let (m, cv) = &*self.0;
        let g = lock(m);
        if g.state.active() && g.seq <= seen {
            let _ = cv.wait_timeout_while(g, timeout, |p| p.state.active() && p.seq <= seen);
        }
    }

    /// Wait until the run ends, at most `timeout`.
    pub fn wait_end(&self, timeout: Duration) {
        let (m, cv) = &*self.0;
        let g = lock(m);
        let _ = cv.wait_timeout_while(g, timeout, |p| p.state.active());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_error_of_run_names_the_criteria_that_are_met_already() {
        assert_eq!(met_in("the stopping criterion \"Drag converged\" is met already: raise it"), Some("Drag converged"));
        assert_eq!(met_in("the stopping criteria \"Drag converged and Residual limit\" are met already"), Some("Drag converged and Residual limit"));
        assert_eq!(met_in("a run is going: stop it first"), None);
    }

    /// (`cause` of Studio's box takes what is said before the colon)
    #[test]
    fn a_run_of_another_version_that_cannot_go_on_says_whose_it_is() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-other-version-{}", std::process::id()));
        let file = dir.join("restart").join("restart-0000000040.fcck");
        let e = fluidcraft_case::CheckpointError::Mismatch("the checkpoint is for another mesh".into());
        // no run is known there
        assert!(cannot_continue(&file, &e).starts_with("cannot continue from "));
        for (version, first) in [("0.1.0", "FluidCraft 0.1.0 saved this run, and "), (env!("CARGO_PKG_VERSION"), "cannot continue from ")] {
            let m = fluidcraft_case::results::RunManifest { fluidcraft_version: version.into(), ..fluidcraft_case::results::RunManifest::new(1, "fv_rans") };
            std::fs::create_dir_all(&dir).unwrap();
            std::fs::write(dir.join("run.json"), serde_json::to_string(&m).unwrap()).unwrap();
            let t = cannot_continue(&file, &e);
            assert!(t.starts_with(first) && t.contains("another mesh") && t.contains("restart-0000000040.fcck"), "{t}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn requests_that_come_while_the_mesh_is_made_reach_the_solver_in_order() {
        let (tx, rx) = channel();
        let mut q = Requests::new(rx);
        assert!(!q.stop_asked());
        tx.send(RunRequest::Normalisation(Normalisation::Off)).unwrap();
        tx.send(RunRequest::Scenes(Default::default())).unwrap();
        assert!(!q.stop_asked());
        tx.send(RunRequest::Normalisation(Normalisation::First5)).unwrap();
        assert!(matches!(q.try_recv(), Ok(RunRequest::Normalisation(Normalisation::Off))));
        assert!(matches!(q.recv(), Ok(RunRequest::Scenes(_))));
        assert!(matches!(q.try_recv(), Ok(RunRequest::Normalisation(Normalisation::First5))));
        assert!(matches!(q.try_recv(), Err(TryRecvError::Empty)));
        // a stop is seen for as long as nobody has taken it
        tx.send(RunRequest::Normalisation(Normalisation::Off)).unwrap();
        tx.send(RunRequest::Stop).unwrap();
        assert!(q.stop_asked() && q.stop_asked());
        assert!(matches!(q.try_recv(), Ok(RunRequest::Normalisation(_))));
        assert!(q.stop_asked() && matches!(q.try_recv(), Ok(RunRequest::Stop)) && !q.stop_asked());
        // one that came while the run was on its way to its end is forgotten, and nothing else is
        tx.send(RunRequest::Stop).unwrap();
        tx.send(RunRequest::Normalisation(Normalisation::Off)).unwrap();
        q.forget_stops();
        assert!(!q.stop_asked() && matches!(q.try_recv(), Ok(RunRequest::Normalisation(_))));
        // an owner that has let the run go wants no mesh either
        drop(tx);
        assert!(q.stop_asked() && matches!(q.try_recv(), Err(TryRecvError::Disconnected)));
    }

    /// A run that cannot write to its folder goes on. It says so the first time, not at every sample
    /// after it, and again when it ends.
    #[test]
    fn results_that_could_not_be_written_are_told_when_it_happens_and_at_the_end() {
        let out = std::env::temp_dir().join(format!("fluidcraft-api-lost-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let told = std::cell::RefCell::new(vec![]);
        let sink = |e: RunEvent| match e {
            RunEvent::Note(n) => told.borrow_mut().push(n),
            _ => panic!("only notes"),
        };
        let manifest = || fluidcraft_case::results::RunManifest::new(0, "fv_rans");
        let mut good = RunWriter::create(&out, manifest(), "").unwrap();
        let r = good.sample(1, 0.1, &[]);
        written(&mut good, "samples.csv", r, &sink);
        close(&mut good, "finished", "the step limit".into(), &sink);
        assert!(told.borrow().is_empty(), "{told:?}");

        let mut w = RunWriter::create(&out, manifest(), "").unwrap();
        // a folder with something in it where run.json should be: no system replaces it with a file
        std::fs::remove_file(w.dir.join("run.json")).unwrap();
        std::fs::create_dir_all(w.dir.join("run.json").join("x")).unwrap();
        for _ in 0..3 {
            let r = w.write_manifest();
            written(&mut w, "run.json", r, &sink);
        }
        assert_eq!(told.borrow().len(), 1, "{told:?}");
        assert!(told.borrow()[0].contains("writing run.json to"), "{told:?}");
        close(&mut w, "finished", "the step limit".into(), &sink);
        assert_eq!(told.borrow().len(), 2, "{told:?}");
        assert!(told.borrow()[1].contains("some results of this run are missing") && told.borrow()[1].contains("run.json: "), "{told:?}");
        std::fs::remove_dir_all(&out).ok();
    }

    /// The graphics library panics at what a driver refuses: the run goes to the processor with the
    /// reason, as it does when no card is found.
    #[test]
    fn a_fault_of_the_graphics_card_leaves_the_run_to_the_processor() {
        let (mut gpu, mut why) = (true, None);
        let r = with_fallback(&mut gpu, &mut why, |g| if g { panic!("wgpu error: Out of Memory") } else { Ok(7) });
        assert_eq!((r, gpu, why.as_deref()), (Ok(7), false, Some("wgpu error: Out of Memory")));
        assert_eq!(with_fallback(&mut gpu, &mut why, |g| if g { Err("asked again".into()) } else { Ok(8) }), Ok(8));
    }

    /// What a residual plot shows in each normalisation: the finite-volume solver's residuals as
    /// it scales them (Solver, and Off: it has no others) or over their largest of the first 5
    /// measurements; the lattice Boltzmann solver's over their largest of the first 5 (Solver and
    /// First 5) or raw (Off). A row is read as the case's residual plot shows it.
    #[test]
    fn residual_rows_in_each_normalisation() {
        use Normalisation::{First5, Off, Solver};
        let r = |v: f64| vec![Residual { field: "p".into(), value: v }];
        let (mut fv, mut lbm) = (Normaliser::default(), Normaliser::default());
        let rows: Vec<(ResidualRow, ResidualRow)> = [0.5, 2.0, 1.0, 1.0, 1.0, 4.0, 0.01]
            .iter()
            .enumerate()
            .map(|(k, v)| (ResidualRow::scaled(k + 1, 0.0, r(*v), &mut fv, First5), ResidualRow::lattice(k + 1, 0.0, r(*v), &mut lbm, Solver)))
            .collect();
        // the largest of the first five is 2: the sixth (4) does not count
        let (f, l) = &rows[6];
        assert_eq!([Solver, First5, Off].map(|n| f.value(0, n)), [Some(0.01), Some(0.005), Some(0.01)]);
        assert_eq!([Solver, First5, Off].map(|n| l.value(0, n)), [Some(0.005), Some(0.005), Some(0.01)]);
        assert_eq!((f.read(), l.read()), (r(0.005), r(0.005)));
        assert_eq!(f.shown(Off), r(0.01));
        // each of the first five over the largest so far
        assert_eq!(rows[0].0.value(0, First5), Some(1.0));
        assert_eq!(rows[2].0.value(0, First5), Some(0.5));
    }

    /// Chunks of 24 steps, 0.1 s apart on the GPU (240 steps/s), where every tenth one draws a
    /// picture that takes 0.098 s: the chunk after it is collected 2 ms later.
    fn collections() -> Vec<(f64, usize)> {
        let mut t = 0.0;
        let mut out = vec![];
        for k in 0..60 {
            t += if k % 10 == 9 { 0.002 } else if k % 10 == 8 { 0.198 } else { 0.1 };
            out.push((t, 24));
        }
        out
    }

    #[test]
    fn throughput_is_the_steps_over_the_last_seconds_not_one_chunk() {
        let t0 = Instant::now();
        let mut r = Throughput::default();
        r.start(t0);
        let mut last = 0.0;
        for (t, steps) in collections() {
            last = r.add(t0 + Duration::from_secs_f64(t), steps);
            // one chunk alone would say 24 / 0.002 = 12 000 steps/s after every picture
            assert!(last < 400.0, "{last} steps/s at {t} s");
        }
        assert!((last - 240.0).abs() < 0.1 * 240.0, "{last} steps/s at the end");
    }

    #[test]
    fn the_first_chunks_count_from_the_first_submission() {
        let t0 = Instant::now();
        let mut r = Throughput::default();
        r.start(t0);
        // a second chunk collected right after the first does not make the rate jump
        assert!((r.add(t0 + Duration::from_millis(100), 24) - 240.0).abs() < 1.0);
        assert!((r.add(t0 + Duration::from_millis(101), 24) - 475.2).abs() < 1.0);
        // a second start (after a drain) keeps the window
        r.start(t0 + Duration::from_secs(5));
        assert_eq!(r.chunks.len(), 3);
        // the rate says what the computer does once the window spans two seconds
        assert!(!r.settled());
        r.add(t0 + Duration::from_millis(2101), 480);
        assert!(r.settled());
    }
}
