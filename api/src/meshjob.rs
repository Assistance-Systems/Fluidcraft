// SPDX-License-Identifier: AGPL-3.0-or-later
//! Meshing in the background, with its progress and Cancel (STAR-CCM+ shows the mesher's stages in
//! its Output window and can interrupt it). Each mesh being made is a [`Job`] with the stage it is
//! at (plan, read, refine, snap, prism layers, check), the fraction of that stage done and a Cancel
//! flag the mesher looks at between and inside its stages. Jobs are found by the digest of their
//! mesh's inputs, so the same mesh asked for twice is made once: `mesh.make` with `wait_s` waits for
//! its job only so long and says where it is ("Meshing Auto: snapping 60 %"), `mesh.cancel` stops
//! it, `mesh.status` shows it, and Studio's status bar shows it with a Cancel button. A run that is
//! stopped only leaves the job: the mesher goes on while someone else wants the same mesh.

use crate::commands::{ApiError, Output};
use crate::mesh::{Made, PartBox, Recipe, Source};
use fluidcraft::case::Case;
use fluidcraft_mesh::progress::{Progress, Stage};
use serde_json::{json, Value};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};
use std::time::{Duration, Instant};

/// What a cancelled job's mesher says.
pub const CANCELLED: &str = "meshing was cancelled";

/// What a job ends with: the mesh (also kept in memory), or why there is none.
pub type Outcome = Result<Arc<Made>, String>;

/// A mesh being made on a thread of its own.
pub struct Job {
    /// The mesh object's name.
    pub mesh: String,
    /// The digest of its inputs.
    pub hash: String,
    cancel: AtomicBool,
    /// How many want its mesh: who started it, and everyone who has joined it since.
    wanted: AtomicUsize,
    at: Mutex<(Stage, f64)>,
    done: Mutex<Option<Outcome>>,
    ended: Condvar,
    started: Instant,
}

impl Job {
    fn new(mesh: &str, hash: String) -> Job {
        Job {
            mesh: mesh.to_string(),
            hash,
            cancel: AtomicBool::new(false),
            wanted: AtomicUsize::new(1),
            at: Mutex::new((Stage::Plan, 1.0)),
            done: Mutex::new(None),
            ended: Condvar::new(),
            started: Instant::now(),
        }
    }

    /// The stage it is at, and the fraction of that stage done (0 to 1).
    pub fn at(&self) -> (Stage, f64) {
        *self.at.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// "Meshing Auto: snapping 60 %", or "Meshing Auto: cancelling" once asked to stop.
    pub fn text(&self) -> String {
        let (stage, f) = self.at();
        if self.cancelled() {
            return format!("Meshing {}: cancelling", self.mesh);
        }
        format!("Meshing {}: {} {:.0} %", self.mesh, stage.word(), 100.0 * f)
    }

    /// Ask the mesher to stop; it does so at its next look at the flag (well under a second).
    pub fn cancel(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    pub fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }

    /// One of those who wanted the mesh does not any more (a run that is stopped). The mesher
    /// stops when nobody is left.
    pub(crate) fn leave(&self) {
        // (nobody joins in between: see [`join`])
        let _jobs = jobs().lock().unwrap_or_else(|e| e.into_inner());
        if self.wanted.fetch_sub(1, Ordering::Relaxed) <= 1 {
            self.cancel();
        }
    }

    /// Seconds since it started.
    pub fn seconds(&self) -> f64 {
        self.started.elapsed().as_secs_f64()
    }

    /// Whether it has ended: the mesh is made, or the mesher stopped without one.
    pub fn over(&self) -> bool {
        self.done.lock().unwrap_or_else(|e| e.into_inner()).is_some()
    }

    /// Wait for it to end, at most `wait` (until it ends when None): how it ended, or None while
    /// it is still meshing.
    pub fn wait(&self, wait: Option<Duration>) -> Option<Outcome> {
        let deadline = wait.map(|w| Instant::now() + w);
        let mut done = self.done.lock().unwrap_or_else(|e| e.into_inner());
        loop {
            if let Some(r) = done.as_ref() {
                return Some(r.clone());
            }
            done = match deadline {
                None => self.ended.wait(done).unwrap_or_else(|e| e.into_inner()),
                Some(d) => {
                    let left = d.saturating_duration_since(Instant::now());
                    if left.is_zero() {
                        return None;
                    }
                    self.ended.wait_timeout(done, left).unwrap_or_else(|e| e.into_inner()).0
                }
            };
        }
    }

    /// Where it is, as JSON: the mesh, `state` ("meshing" or "cancelling"), the stage (its key
    /// and its word), the fraction and percent of it done, a line to read and the seconds since
    /// it started.
    pub fn json(&self) -> Value {
        let (stage, f) = self.at();
        json!({
            "mesh": self.mesh,
            "state": if self.cancelled() { "cancelling" } else { "meshing" },
            "stage": stage.key(),
            "stage_text": stage.word(),
            "fraction": f,
            "percent": (100.0 * f).round(),
            "text": self.text(),
            "seconds": (self.seconds() * 10.0).round() / 10.0,
        })
    }
}

/// The jobs that are meshing now, oldest first.
fn jobs() -> &'static Mutex<Vec<Arc<Job>>> {
    static JOBS: OnceLock<Mutex<Vec<Arc<Job>>>> = OnceLock::new();
    JOBS.get_or_init(Default::default)
}

/// Every job meshing now, oldest first.
pub fn all() -> Vec<Arc<Job>> {
    jobs().lock().unwrap_or_else(|e| e.into_inner()).clone()
}

/// The job making mesh object `name` now, if any.
pub fn running(name: &str) -> Option<Arc<Job>> {
    jobs().lock().unwrap_or_else(|e| e.into_inner()).iter().rev().find(|j| j.mesh == name).cloned()
}

/// Join the job making the mesh with inputs `hash` now, if any: whoever joins wants its mesh, until
/// it is made or they [`Job::leave`]. One that was told to stop makes no mesh any more, though its
/// mesher may take a moment to end.
pub(crate) fn join(hash: &str) -> Option<Arc<Job>> {
    join_in(&jobs().lock().unwrap_or_else(|e| e.into_inner()), hash)
}

fn join_in(all: &[Arc<Job>], hash: &str) -> Option<Arc<Job>> {
    let j = all.iter().find(|j| j.hash == hash && !j.cancelled())?;
    j.wanted.fetch_add(1, Ordering::Relaxed);
    Some(j.clone())
}

/// Make `recipe` (mesh object `name`) on a thread of its own, or join the job already making the
/// same mesh. The mesh it makes is kept in memory ([`crate::mesh::remember`]), where
/// [`crate::mesh::obtain`] finds it.
pub fn start(name: &str, recipe: Recipe) -> Arc<Job> {
    start_on(name, Arc::new(recipe), None)
}

/// [`start`] on `threads` CPU threads of its own (all the computer has when None).
pub(crate) fn start_on(name: &str, recipe: Arc<Recipe>, threads: Option<usize>) -> Arc<Job> {
    let hash = recipe.inputs().hash();
    let mut all = jobs().lock().unwrap_or_else(|e| e.into_inner());
    if let Some(j) = join_in(&all, &hash) {
        return j;
    }
    let job = Arc::new(Job::new(name, hash));
    all.push(job.clone());
    drop(all);
    let j = job.clone();
    let spawned = std::thread::Builder::new().name("mesher".into()).spawn(move || {
        let report = |s: Stage, f: f64| *j.at.lock().unwrap_or_else(|e| e.into_inner()) = (s, f);
        // a mesher that panics still ends its job, so nobody waits for it for ever
        let make = || recipe.make_with(&Progress::new(&report, &j.cancel));
        let pool = threads.and_then(|n| rayon::ThreadPoolBuilder::new().num_threads(n.max(1)).build().ok());
        let made = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| match &pool {
            Some(p) => p.install(make),
            None => make(),
        }));
        let r = match made {
            Ok(r) => r.map(Arc::new),
            Err(p) => Err(format!("the mesher failed: {}", p.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| p.downcast_ref::<String>().cloned()).unwrap_or_default())),
        };
        if let Ok(m) = &r {
            crate::mesh::remember(m.clone());
        }
        end(&j, r);
    });
    if let Err(e) = spawned {
        end(&job, Err(format!("the mesher could not start: {e}")));
    }
    job
}

/// The job is over: out of the list, and its outcome for whoever waits.
fn end(job: &Arc<Job>, r: Outcome) {
    jobs().lock().unwrap_or_else(|e| e.into_inner()).retain(|x| !Arc::ptr_eq(x, job));
    *job.done.lock().unwrap_or_else(|e| e.into_inner()) = Some(r);
    job.ended.notify_all();
}

/// Where a mesh asked for stands.
#[derive(Clone, Debug, PartialEq)]
pub enum Asked {
    /// In memory or kept with the case and up to date already.
    Ready,
    /// Made now, by its job.
    Made,
    /// Still being made: where its job is ([`Job::json`]).
    Meshing(Value),
}

/// Make mesh `name` of the case in the background unless it is in memory or kept and up to date
/// already, and wait for it at most `wait` (until it is made when None). Once it is ready,
/// [`crate::mesh::obtain`] has it at once. The error when it could not be made or was cancelled
/// ([`CANCELLED`]).
pub fn make(case: &Case, case_file: Option<&Path>, name: &str, part_box: Option<PartBox>, wait: Option<Duration>) -> Result<Asked, String> {
    let r = crate::mesh::recipe(case, name, part_box)?;
    let hash = r.inputs().hash();
    let kept = case.meshes.by_name(name).and_then(|m| m.generated.as_ref()).is_some_and(|g| g.inputs_hash == hash && crate::mesh::available(case_file, g).is_ok());
    if kept || crate::mesh::recall(&hash).is_some() {
        return Ok(Asked::Ready);
    }
    let job = join(&hash).unwrap_or_else(|| start(name, r));
    match job.wait(wait) {
        None => Ok(Asked::Meshing(job.json())),
        Some(Ok(_)) => Ok(Asked::Made),
        Some(Err(e)) => Err(e),
    }
}

/// [`crate::mesh::obtain`] through a job: a mesh that has to be made is made in the background,
/// where `mesh.status`, `mesh.cancel` and Studio's status bar see it and can stop it.
pub fn obtain(case: &Case, case_file: Option<&Path>, keep: bool, name: &str, part_box: Option<PartBox>) -> Result<(Arc<Made>, Recipe, Source), String> {
    let asked = make(case, case_file, name, part_box, None)?;
    let (m, r, source) = crate::mesh::obtain(case, case_file, keep, name, part_box)?;
    Ok((m, r, if asked == Asked::Made { Source::Made } else { source }))
}

/// `mesh.make` with `wait_s` for a host whose commands hold up everything else while they run
/// (Studio's window): the mesh is started with a call that does not wait, the wait is done here,
/// off the host, and a second call keeps the mesh. `run` runs `mesh.make` with the params given
/// on the host.
pub fn make_off_host(params: &Value, run: &mut dyn FnMut(Value) -> Result<Output, ApiError>) -> Result<Output, ApiError> {
    let Some(w) = params.get("wait_s").and_then(Value::as_f64).filter(|w| w.is_finite() && *w > 0.0) else {
        return run(params.clone());
    };
    let mut quick = params.clone();
    quick["wait_s"] = json!(0.0);
    let first = run(quick.clone())?;
    if first.json.get("state").and_then(Value::as_str) != Some("meshing") {
        return Ok(first);
    }
    if let Some(job) = first.json.get("mesh").and_then(Value::as_str).and_then(running) {
        job.wait(Some(Duration::from_secs_f64(w.min(86_400.0))));
    }
    run(quick)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_job_waits_and_says_where_it_is() {
        let job = Arc::new(Job::new("Auto", "h".into()));
        *job.at.lock().unwrap() = (Stage::Snap, 0.6);
        assert_eq!(job.text(), "Meshing Auto: snapping 60 %");
        assert_eq!((job.json()["stage"].as_str(), job.json()["percent"].as_f64()), (Some("snap"), Some(60.0)));
        assert!(job.wait(Some(Duration::from_millis(10))).is_none());
        job.cancel();
        assert_eq!((job.text().as_str(), job.json()["state"].as_str()), ("Meshing Auto: cancelling", Some("cancelling")));
        let j = job.clone();
        std::thread::spawn(move || end(&j, Err(CANCELLED.into())));
        assert_eq!(job.wait(None).map(|r| r.err()), Some(Some(CANCELLED.to_string())));
    }

    /// A job of its own, among those that are meshing, that no mesher works on.
    fn listed(mesh: &str, hash: String) -> Arc<Job> {
        let job = Arc::new(Job::new(mesh, hash));
        jobs().lock().unwrap().push(job.clone());
        job
    }

    #[test]
    fn a_mesh_is_made_for_as_long_as_someone_wants_it() {
        // a run makes its mesh, and Generate mesh asks for the same one
        let run = listed("Shared", "a mesh two want".into());
        let kept = join("a mesh two want").expect("the job is going");
        assert!(Arc::ptr_eq(&run, &kept));
        run.leave();
        assert!(!run.cancelled(), "the run was stopped: Generate mesh still wants it");
        kept.leave();
        assert!(run.cancelled(), "nobody does any more");
        // its mesher takes a moment to stop: whoever wants the mesh now starts another
        assert!(join("a mesh two want").is_none());
        end(&run, Err(CANCELLED.into()));
        assert!(all().iter().all(|j| j.mesh != "Shared"));
    }

    #[test]
    fn a_run_whose_mesh_file_is_cancelled_does_not_read_it_again() {
        use crate::run::{Requests, RunEvent};
        use fluidcraft::case::{MeshKind, MeshSpec, PolySource, SolverMethod};
        let file = std::env::temp_dir().join(format!("fluidcraft-meshjob-{}.msh", std::process::id()));
        std::fs::write(&file, "no mesh: nobody reads it here").unwrap();
        let mut c = Case::default();
        c.solver.method = SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        c.meshes.add(MeshSpec::new("Hall", MeshKind::Polyhedral { source: PolySource::file(file.clone()) }));
        c.solver.mesh = "Hall".into();
        let job = listed("Hall", crate::mesh::recipe(&c, "Hall", None).unwrap().inputs().hash());
        let (_owner, rx) = std::sync::mpsc::channel();
        let mut rx = Requests::new(rx);
        // the run is told which job reads its mesh, and someone cancels that
        let sink = |e: RunEvent| {
            if let RunEvent::Meshing(j) = e {
                j.cancel();
                end(&j, Err(CANCELLED.into()));
            }
        };
        assert_eq!(crate::fv::cells_before_run(&c, None, &sink, &mut rx), None);
        assert!(job.over() && rx.stop_asked());
        // where it goes on to make its mesh it stops, before it starts a job
        let r = crate::mesh::for_run(&c, None, &|_| {}, &mut |job| {
            assert!(job.is_none());
            rx.stop_asked()
        });
        assert_eq!(r.err().as_deref(), Some(CANCELLED));
        let _ = std::fs::remove_file(&file);
    }
}
