// SPDX-License-Identifier: AGPL-3.0-or-later
//! Detached runs and the job queue.
//!
//! A job is a copy of the case, taken when it was submitted, waiting in the queue folder. A
//! worker process (`fluidcraft-mcp --jobs`) runs the queued jobs one after another, with no
//! window, so a long run goes on when Studio is closed or the agent's session ends. Each job
//! writes the ordinary result folder ([`fluidcraft_case::results`]); its progress is in that
//! folder's `run.json`, so Studio and agents can follow it and read the results as usual.
//!
//! A job whose worker died (the machine restarted, the process was killed) continues from its
//! run's newest restart file the next time a worker starts or the queue is listed
//! ([`recover`]); a run without one is marked failed.
//!
//! Queue folder: `FLUIDCRAFT_JOBS_DIR`, or `jobs/` beside the control folder. Each job is
//! `<id>.json` ([`Job`]) and `<id>.fluidcraft.toml` (the case); `<id>.cancel` asks the worker to
//! stop it.

use crate::Session;
use fluidcraft::case::Case;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use std::time::Duration;

pub fn jobs_dir() -> PathBuf {
    if let Some(d) = std::env::var_os("FLUIDCRAFT_JOBS_DIR") {
        return PathBuf::from(d);
    }
    let c = crate::control::control_dir();
    c.parent().map(|p| p.join("jobs")).unwrap_or_else(|| c.join("jobs"))
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Job {
    pub id: String,
    /// Plain name: the case file's name, or what the submitter called it.
    pub name: String,
    /// The case file it was submitted from (the job runs its own copy).
    pub case_file: Option<PathBuf>,
    pub history_every_s: Option<f64>,
    /// "queued", "running", "finished", "stopped", "failed" or "cancelled".
    pub state: String,
    pub submitted_ms: u64,
    pub started_ms: Option<u64>,
    pub finished_ms: Option<u64>,
    /// The worker running it.
    pub pid: Option<u32>,
    /// Its result folder, once it runs.
    pub run_dir: Option<PathBuf>,
    pub reason: Option<String>,
    /// Continue from this restart file instead of starting afresh (set when a job is picked up
    /// again after its worker died).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resume: Option<PathBuf>,
    /// How many times the job was continued after its worker died.
    #[serde(default)]
    pub continued: u32,
    /// The CPU threads the job was submitted with (`job.submit` threads); the case's own
    /// setting, or automatic, when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub threads: Option<usize>,
    /// Where the job stands in the queue, as a time stamp in ms: queued jobs run in the order of
    /// this (its submission time when absent). `job.move` changes it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub queue_at: Option<u64>,
}

/// Times a job is continued after its worker died before it counts as failed (a run that
/// takes its worker down every time does not loop forever).
pub const MAX_CONTINUES: u32 = 5;

impl Job {
    pub fn done(&self) -> bool {
        !matches!(self.state.as_str(), "queued" | "running")
    }

    /// The key queued jobs run in the order of.
    fn order_key(&self) -> (u64, &str) {
        (self.queue_at.unwrap_or(self.submitted_ms), self.id.as_str())
    }
}

fn job_file(dir: &Path, id: &str) -> PathBuf {
    dir.join(format!("{id}.json"))
}

fn case_file(dir: &Path, id: &str) -> PathBuf {
    dir.join(format!("{id}.fluidcraft.toml"))
}

fn cancel_file(dir: &Path, id: &str) -> PathBuf {
    dir.join(format!("{id}.cancel"))
}

fn log_file(dir: &Path, id: &str) -> PathBuf {
    dir.join(format!("{id}.log"))
}

pub fn write(dir: &Path, j: &Job) -> std::io::Result<()> {
    // the worker, and every program that shows the queue or changes it, can write a job at the same moment
    fluidcraft_case::restart::write_atomic(&job_file(dir, &j.id), serde_json::to_string_pretty(j).unwrap_or_default().as_bytes())
}

pub fn read(dir: &Path, id: &str) -> Option<Job> {
    serde_json::from_str(&std::fs::read_to_string(job_file(dir, id)).ok()?).ok()
}

/// All jobs, oldest first. A running job whose worker has gone is shown as failed.
pub fn list(dir: &Path) -> Vec<Job> {
    let mut v: Vec<Job> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.path().extension().is_some_and(|x| x == "json"))
        .filter_map(|e| serde_json::from_str(&std::fs::read_to_string(e.path()).ok()?).ok())
        .collect();
    for j in v.iter_mut() {
        if j.state == "running" && j.pid.is_some_and(|p| !crate::recovery::pid_alive(p)) {
            j.state = "failed".into();
            j.reason = Some("the worker stopped unexpectedly".into());
        }
    }
    v.sort_by(|a, b| a.order_key().cmp(&b.order_key()));
    v
}

/// Jobs whose worker died while they ran: each goes back in the queue to continue from its
/// run's newest restart file, or is marked failed when it has none (or was continued too often).
/// Returns a line per job.
pub fn recover(dir: &Path) -> Vec<String> {
    let mut notes = vec![];
    let raw: Vec<Job> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.path().extension().is_some_and(|x| x == "json"))
        .filter_map(|e| serde_json::from_str(&std::fs::read_to_string(e.path()).ok()?).ok())
        .collect();
    for mut j in raw {
        if j.state != "running" || !j.pid.is_some_and(|p| p != std::process::id() && !crate::recovery::pid_alive(p)) {
            continue;
        }
        let newest = j.run_dir.as_ref().and_then(|d| fluidcraft_case::restart::RestartDir::new(d.join("restart"), 1).latest()).map(|(info, _, _)| info);
        match newest {
            Some(info) if j.continued < MAX_CONTINUES => {
                notes.push(format!("job {} ({}) continues from step {} of its restart file after its runner stopped", j.id, j.name, info.step));
                j.state = "queued".into();
                j.resume = Some(info.path);
                j.continued += 1;
                j.pid = None;
                j.reason = Some(format!("continued from its restart file at step {} after the job runner stopped", info.step));
            }
            _ => {
                notes.push(format!("job {} ({}) failed: its runner stopped and there is no restart file to continue from", j.id, j.name));
                j.state = "failed".into();
                j.finished_ms = Some(fluidcraft_case::results::now_ms());
                j.reason = Some(if j.continued >= MAX_CONTINUES {
                    format!("the job runner stopped {} times during this job", j.continued + 1)
                } else {
                    "the job runner stopped (machine restarted?) and the run had no restart file to continue from".into()
                });
            }
        }
        let _ = write(dir, &j);
    }
    notes
}

/// A new job id (two submits in the same millisecond still get their own) and the time.
fn new_id(dir: &Path) -> (String, u64) {
    let now = fluidcraft_case::results::now_ms();
    static SEQ: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let mut seq = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let mut id = format!("{now}-{}-{seq}", std::process::id());
    while job_file(dir, &id).exists() {
        seq = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        id = format!("{now}-{}-{seq}", std::process::id());
    }
    (id, now)
}

/// Put a copy of the session's case in the queue. Paths in it are made absolute (the part,
/// the output folder) so the job runs and writes where the case would.
pub fn submit(s: &Session, dir: &Path, name: Option<String>, history_every_s: Option<f64>, threads: Option<usize>) -> Result<Job, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut case: Case = s.case.clone();
    // the job's own CPU threads: its copy of the case takes them, the case here keeps its own
    if threads.is_some() {
        case.solver.numerics.set_threads(threads.map(|t| t as f64))?;
    }
    case.tunnel.out = s.output_dir();
    if case.tunnel.out.is_relative() {
        case.tunnel.out = std::env::current_dir().map(|d| d.join(&case.tunnel.out)).unwrap_or(case.tunnel.out);
    }
    let (id, now) = new_id(dir);
    let name = name.unwrap_or_else(|| {
        s.case_path.as_deref().and_then(Path::file_name).map(|n| n.to_string_lossy().trim_end_matches(".fluidcraft.toml").trim_end_matches(".flowcraft.toml").to_string()).unwrap_or_else(|| "Unsaved case".into()) // rename-keep: old case files
    });
    // the job runs in another process: it finds its generated meshes by their files (written to
    // the queue's `meshes` folder when the case was not saved since they were made)
    crate::mesh::for_run_copy(&mut case, s.case_path.as_deref(), Some(&dir.join("meshes")));
    std::fs::write(case_file(dir, &id), case.to_toml().map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let j = Job {
        id,
        name,
        case_file: s.case_path.clone(),
        history_every_s,
        state: "queued".into(),
        submitted_ms: now,
        started_ms: None,
        finished_ms: None,
        pid: None,
        run_dir: None,
        reason: None,
        resume: None,
        continued: 0,
        threads,
        queue_at: None,
    };
    write(dir, &j).map_err(|e| e.to_string())?;
    Ok(j)
}

/// Cancel a job: a queued one is taken out, a running one is stopped by its worker.
pub fn cancel(dir: &Path, id: &str) -> Result<Job, String> {
    let mut j = read(dir, id).ok_or_else(|| format!("no job `{id}`; job.list shows the jobs"))?;
    match j.state.as_str() {
        "queued" => {
            j.state = "cancelled".into();
            j.finished_ms = Some(fluidcraft_case::results::now_ms());
            write(dir, &j).map_err(|e| e.to_string())?;
        }
        "running" => std::fs::write(cancel_file(dir, id), b"").map_err(|e| e.to_string())?,
        s => return Err(format!("job `{id}` is already {s}")),
    }
    Ok(j)
}

/// Run a job again: its case and settings (name, history interval, CPU threads) as a new job at
/// the end of the queue.
pub fn rerun(dir: &Path, id: &str) -> Result<Job, String> {
    let old = read(dir, id).ok_or_else(|| format!("no job `{id}`; job.list shows the jobs"))?;
    let from = case_file(dir, id);
    if !from.is_file() {
        return Err(format!("the case of job `{id}` is no longer in the queue folder ({}), so it cannot run again", from.display()));
    }
    let (new, now) = new_id(dir);
    std::fs::copy(&from, case_file(dir, &new)).map_err(|e| format!("{}: {e}", from.display()))?;
    let j = Job { id: new, state: "queued".into(), submitted_ms: now, started_ms: None, finished_ms: None, pid: None, run_dir: None, reason: None, resume: None, continued: 0, queue_at: None, ..old };
    write(dir, &j).map_err(|e| e.to_string())?;
    Ok(j)
}

/// Move a queued job to `position` among the queued jobs (1: the next to run; beyond the end:
/// the last). The jobs keep the places they had among the finished ones. Returns the position
/// it has now.
pub fn move_to(dir: &Path, id: &str, position: usize) -> Result<usize, String> {
    let j = read(dir, id).ok_or_else(|| format!("no job `{id}`; job.list shows the jobs"))?;
    if j.state != "queued" {
        return Err(format!("job `{id}` is {}: only a queued job can be moved", j.state));
    }
    let mut queued: Vec<Job> = list(dir).into_iter().filter(|x| x.state == "queued").collect();
    let from = queued.iter().position(|x| x.id == id).ok_or_else(|| format!("job `{id}` is not in the queue"))?;
    let at = position.clamp(1, queued.len()) - 1;
    // the queue's places (time stamps) stay where they are; the jobs take them in the new order
    let mut keys: Vec<u64> = queued.iter().map(|x| x.order_key().0).collect();
    for i in 1..keys.len() {
        keys[i] = keys[i].max(keys[i - 1] + 1);
    }
    let moved = queued.remove(from);
    queued.insert(at, moved);
    for (x, k) in queued.iter_mut().zip(keys) {
        if x.queue_at != Some(k) {
            x.queue_at = Some(k);
            write(dir, x).map_err(|e| e.to_string())?;
        }
    }
    Ok(at + 1)
}

/// The place of each queued job among the queued jobs, from 1: the next to run is 1.
pub fn positions(jobs: &[Job]) -> std::collections::HashMap<String, usize> {
    jobs.iter().filter(|j| j.state == "queued").enumerate().map(|(i, j)| (j.id.clone(), i + 1)).collect()
}

/// The last `lines` lines of a job's output (what the Output window shows for a run: its notes,
/// the iteration table, how it ended), and how many lines it has in all. A job that has not
/// started has none.
pub fn log(dir: &Path, id: &str, lines: usize) -> Result<(Vec<String>, usize), String> {
    read(dir, id).ok_or_else(|| format!("no job `{id}`; job.list shows the jobs"))?;
    let text = std::fs::read_to_string(log_file(dir, id)).unwrap_or_default();
    let all: Vec<&str> = text.lines().collect();
    let from = all.len().saturating_sub(lines);
    Ok((all[from..].iter().map(|l| l.to_string()).collect(), all.len()))
}

/// Append lines to a job's log.
fn append_log(dir: &Path, id: &str, lines: &[String]) {
    use std::io::Write;
    if lines.is_empty() {
        return;
    }
    if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(log_file(dir, id)) {
        let _ = f.write_all(lines.join("\n").as_bytes());
        let _ = f.write_all(b"\n");
    }
}

/// Whether a worker is running for this queue.
pub fn worker_alive(dir: &Path) -> bool {
    std::fs::read_to_string(dir.join("worker.pid")).ok().and_then(|t| t.trim().parse::<u32>().ok()).is_some_and(|p| p != std::process::id() && crate::recovery::pid_alive(p))
}

/// Start a worker process for the queue unless one runs. The worker is `fluidcraft-mcp` next to
/// this program (or `FLUIDCRAFT_MCP_BIN`).
pub fn spawn_worker(dir: &Path) -> Result<Option<u32>, String> {
    if worker_alive(dir) {
        return Ok(None);
    }
    let exe = std::env::var_os("FLUIDCRAFT_MCP_BIN").map(PathBuf::from).unwrap_or_else(|| {
        let me = std::env::current_exe().unwrap_or_default();
        me.with_file_name(if cfg!(windows) { "fluidcraft-mcp.exe" } else { "fluidcraft-mcp" })
    });
    if !exe.exists() {
        return Err(format!("the job runner {} was not found; install fluidcraft-mcp next to FluidCraft, or set FLUIDCRAFT_MCP_BIN", exe.display()));
    }
    let child = fluidcraft::process::command(&exe)
        .arg("--jobs")
        .env("FLUIDCRAFT_JOBS_DIR", dir)
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .spawn()
        .map_err(|e| format!("{}: {e}", exe.display()))?;
    Ok(Some(child.id()))
}

/// Run queued jobs one after another until none is left (the worker's main loop). Returns
/// how many ran.
pub fn work(dir: &Path) -> usize {
    let _ = std::fs::create_dir_all(dir);
    if worker_alive(dir) {
        return 0;
    }
    let _ = std::fs::write(dir.join("worker.pid"), std::process::id().to_string());
    // a job in the background leaves a core free, so that Studio stays responsive
    crate::run::leave_cores_free(1);
    for line in recover(dir) {
        eprintln!("fluidcraft: {line}");
    }
    let mut n = 0;
    while let Some(mut j) = list(dir).into_iter().find(|j| j.state == "queued") {
        n += 1;
        j.state = "running".into();
        j.pid = Some(std::process::id());
        j.started_ms = Some(fluidcraft_case::results::now_ms());
        let _ = write(dir, &j);
        // a job that meets a fault of the program has failed, and the next one runs
        let (state, reason) = crate::guard::caught(|| run_one(dir, &mut j)).unwrap_or_else(|e| ("failed".into(), Some(e.to_string())));
        j.state = state;
        j.reason = reason;
        j.finished_ms = Some(fluidcraft_case::results::now_ms());
        let _ = std::fs::remove_file(cancel_file(dir, &j.id));
        let _ = write(dir, &j);
    }
    let _ = std::fs::remove_file(dir.join("worker.pid"));
    n
}

fn run_one(dir: &Path, j: &mut Job) -> (String, Option<String>) {
    // a rerun or a continued job starts its log afresh
    let _ = std::fs::remove_file(log_file(dir, &j.id));
    let case = match Case::load(&case_file(dir, &j.id)) {
        Ok(c) => c,
        Err(e) => {
            append_log(dir, &j.id, &[format!("failed: the job's case could not be read: {e}")]);
            return ("failed".into(), Some(format!("the job's case could not be read: {e}")));
        }
    };
    let mut s = Session::default();
    s.history.by = "job".into();
    let notes = s.adopt_case(case, None);
    if let Some(n) = notes.first() {
        append_log(dir, &j.id, &[format!("failed: {n}")]);
        return ("failed".into(), Some(n.clone()));
    }
    s.history_every = j.history_every_s;
    s.runs_of = j.case_file.clone();
    if let Err(e) = s.start_run_from(j.resume.clone()) {
        append_log(dir, &j.id, &[format!("failed: {e}")]);
        return ("failed".into(), Some(e));
    }
    j.run_dir = s.run_dir.clone();
    let _ = write(dir, j);
    let watch = s.run.as_ref().expect("started").watch();
    // the run's output goes to the job's log as it comes
    let mut logged = 0;
    let mut flush = |s: &Session| {
        if let Some(r) = s.run.as_ref() {
            let new = r.progress(|p| p.log.get(logged..).unwrap_or_default().to_vec());
            logged += new.len();
            append_log(dir, &j.id, &new);
        }
    };
    while watch.active() {
        watch.wait_end(Duration::from_millis(500));
        flush(&s);
        if cancel_file(dir, &j.id).exists() {
            if let Some(r) = s.run.as_ref() {
                r.request(crate::run::RunRequest::Stop);
            }
            watch.wait_end(Duration::from_secs(60));
            flush(&s);
            append_log(dir, &j.id, &["cancelled".to_string()]);
            return ("cancelled".into(), Some("cancelled".into()));
        }
    }
    flush(&s);
    let r = s.run.as_ref().expect("started");
    r.progress(|p| match &p.error {
        Some(e) => ("failed".into(), Some(e.clone())),
        None => (format!("{:?}", p.state).to_lowercase(), p.reason.clone()),
    })
}
