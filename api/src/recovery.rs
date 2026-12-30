// SPDX-License-Identifier: AGPL-3.0-or-later
//! Autosave, crash recovery and named versions.
//!
//! A session that has autosave switched on writes the case to its own recovery file after every
//! change that leaves unsaved work, and removes the file again when the case is saved or the
//! session ends cleanly. A file left behind by a session that is no longer running is work lost
//! in a crash; `recovery.list` finds it and `recovery.open` brings it back.
//!
//! Named versions are copies of the case the user keeps on purpose ("before the finer mesh"),
//! stored next to the case file in `<case>.versions/`. Any two of them, the saved file and the
//! case as it is now can be compared field by field.

use fluidcraft::case::Case;
use fluidcraft_case::restart::move_into_place;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

pub fn now_ms() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(0)
}

/// Where recovery files go: `FLUIDCRAFT_RECOVERY_DIR`, or `recovery/` beside the control folder
/// in FluidCraft's data folder.
pub fn recovery_dir() -> PathBuf {
    if let Some(d) = std::env::var_os("FLUIDCRAFT_RECOVERY_DIR") {
        return PathBuf::from(d);
    }
    let c = crate::control::control_dir();
    c.parent().map(|p| p.join("recovery")).unwrap_or_else(|| c.join("recovery"))
}

/// Whether front ends should switch autosave on (`FLUIDCRAFT_AUTOSAVE=off` switches it off).
pub fn autosave_wanted() -> bool {
    !matches!(std::env::var("FLUIDCRAFT_AUTOSAVE").as_deref(), Ok("off") | Ok("0"))
}

/// What a recovery file was, written beside it as `<id>.json`.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct RecoveryInfo {
    pub id: String,
    pub pid: u32,
    /// The case file the work belongs to (None for a case never saved).
    pub case_path: Option<PathBuf>,
    pub saved_at_ms: u64,
    /// The last change before the autosave, e.g. "boundary.set".
    pub last_change: String,
    pub fluidcraft_version: String,
    /// The folders of the runs the case has made since it was made or opened.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub runs: Vec<PathBuf>,
}

/// A session's autosave: its folder, its id and the case it last wrote.
#[derive(Debug)]
pub struct Autosave {
    pub dir: PathBuf,
    pub id: String,
    last: Option<Case>,
    /// The runs it last wrote.
    last_runs: Vec<PathBuf>,
    last_try_ms: u64,
    /// The newest write failed, and that was said ([`Autosave::told`]).
    failing: bool,
}

impl Autosave {
    pub fn new(dir: PathBuf) -> Autosave {
        let id = format!("{}-{}", std::process::id(), now_ms());
        Autosave { dir, id, last: None, last_runs: vec![], last_try_ms: 0, failing: false }
    }

    fn case_file(&self) -> PathBuf {
        case_file(&self.dir, &self.id)
    }

    /// Write the case (when it differs from what was last written).
    pub fn write(&mut self, case: &Case, case_path: Option<&Path>, runs: Vec<PathBuf>, last_change: &str) -> std::io::Result<bool> {
        self.last_try_ms = now_ms();
        if self.last.as_ref() == Some(case) && self.last_runs == runs {
            return Ok(false);
        }
        std::fs::create_dir_all(&self.dir)?;
        atomic_write(&self.case_file(), case.to_toml()?.as_bytes())?;
        let info = RecoveryInfo {
            id: self.id.clone(),
            pid: std::process::id(),
            case_path: case_path.map(Path::to_path_buf),
            saved_at_ms: now_ms(),
            last_change: last_change.to_string(),
            fluidcraft_version: env!("CARGO_PKG_VERSION").to_string(),
            runs: runs.clone(),
        };
        atomic_write(&info_file(&self.dir, &self.id), serde_json::to_string_pretty(&info).unwrap_or_default().as_bytes())?;
        (self.last, self.last_runs) = (Some(case.clone()), runs);
        Ok(true)
    }

    /// What to tell the user of the outcome `r` of a write: that unsaved work is not kept, the first
    /// time a write fails and again when one fails after a good one.
    pub fn told<T>(&mut self, r: std::io::Result<T>) -> Option<String> {
        let before = std::mem::replace(&mut self.failing, r.is_err());
        let e = r.err().filter(|_| !before)?;
        Some(format!("unsaved work is not kept for recovery: writing to {} failed: {e}. Save the case yourself until this is solved", self.dir.display()))
    }

    /// Milliseconds since the last write attempt (for throttled autosave of GUI edits).
    pub fn since_last_ms(&self) -> u64 {
        now_ms().saturating_sub(self.last_try_ms)
    }

    /// Nothing is unsaved: remove the recovery file.
    pub fn clear(&mut self) {
        let _ = std::fs::remove_file(self.case_file());
        let _ = std::fs::remove_file(info_file(&self.dir, &self.id));
        self.last = None;
    }

    /// Take over a recovered file as this session's own (so it is cleaned up with it).
    pub fn adopt(&mut self, other: &str) {
        let _ = move_into_place(&case_file(&self.dir, other), &self.case_file(), BRIEFLY);
        let _ = std::fs::remove_file(info_file(&self.dir, other));
        self.last = None;
    }
}

fn case_file(dir: &Path, id: &str) -> PathBuf {
    dir.join(format!("{id}.fluidcraft.toml"))
}

fn info_file(dir: &Path, id: &str) -> PathBuf {
    dir.join(format!("{id}.json"))
}

/// How long the copy of unsaved work waits for its place: the window stands still meanwhile, and the next change writes
/// it again.
const BRIEFLY: Duration = Duration::from_millis(200);

fn atomic_write(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    let tmp = path.with_extension("tmp");
    let r = std::fs::write(&tmp, bytes).and_then(|()| move_into_place(&tmp, path, BRIEFLY));
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r
}

/// Whether a process with this id is running (on platforms where that cannot be told, a
/// process is taken to be running so another session's live work is never offered).
pub fn pid_alive(pid: u32) -> bool {
    if pid == std::process::id() {
        return true;
    }
    if cfg!(target_os = "linux") {
        return Path::new(&format!("/proc/{pid}")).exists();
    }
    if cfg!(unix) {
        return std::process::Command::new("kill").args(["-0", &pid.to_string()]).stderr(std::process::Stdio::null()).status().map(|s| s.success()).unwrap_or(true);
    }
    if cfg!(windows) {
        return fluidcraft::process::command("tasklist")
            .args(["/FI", &format!("PID eq {pid}"), "/NH"])
            .output()
            .map(|o| !o.status.success() || String::from_utf8_lossy(&o.stdout).contains(&pid.to_string()))
            .unwrap_or(true);
    }
    true
}

/// Which of these processes are running. On Windows each question to tasklist takes half a
/// second, so more than two are answered from one listing of every process.
fn running(pids: &[u32]) -> HashSet<u32> {
    if cfg!(windows) && pids.len() > 2 {
        let listing = fluidcraft::process::command("tasklist").args(["/NH", "/FO", "CSV"]).output();
        let listed = listing.ok().filter(|o| o.status.success()).map(|o| listed_pids(&String::from_utf8_lossy(&o.stdout))).unwrap_or_default();
        // one without this process in it is cut short, and would make live sessions look dead
        if listed.contains(&std::process::id()) {
            return listed;
        }
    }
    pids.iter().copied().filter(|&p| pid_alive(p)).collect()
}

/// The process ids in `tasklist /NH /FO CSV`: `"System","4","Services","0","59,672 K"`.
fn listed_pids(csv: &str) -> HashSet<u32> {
    csv.lines().filter_map(|l| l.split("\",\"").nth(1)?.parse().ok()).collect()
}

/// Work left behind by sessions that are no longer running, newest first.
pub fn pending(dir: &Path) -> Vec<RecoveryInfo> {
    let mut v: Vec<RecoveryInfo> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.path().extension().is_some_and(|x| x == "json"))
        .filter_map(|e| serde_json::from_str::<RecoveryInfo>(&std::fs::read_to_string(e.path()).ok()?).ok())
        .filter(|i| case_file(dir, &i.id).exists())
        .collect();
    let running = running(&v.iter().map(|i| i.pid).collect::<Vec<_>>());
    v.retain(|i| !running.contains(&i.pid));
    v.sort_by_key(|i| std::cmp::Reverse(i.saved_at_ms));
    v
}

/// Read a recovery file's case.
pub fn load(dir: &Path, id: &str) -> Result<(RecoveryInfo, Case), String> {
    let info = pending(dir).into_iter().find(|i| i.id == id).ok_or_else(|| format!("no recovered work `{id}`; recovery.list shows what there is"))?;
    let text = std::fs::read_to_string(case_file(dir, id)).map_err(|e| e.to_string())?;
    let case = Case::from_toml(&text).map_err(|e| e.to_string())?;
    Ok((info, case))
}

pub fn discard(dir: &Path, id: &str) -> Result<(), String> {
    let info = pending(dir).into_iter().find(|i| i.id == id).ok_or_else(|| format!("no recovered work `{id}`"))?;
    remove(dir, &info.id)
}

/// Throw away several at once, asking only once which processes still run. Returns how many
/// went; an id with nothing left behind (or whose session still runs) is passed over.
pub fn discard_all(dir: &Path, ids: &[&str]) -> Result<usize, String> {
    let (mut gone, mut failed) = (0, None);
    for i in pending(dir).iter().filter(|i| ids.contains(&i.id.as_str())) {
        match remove(dir, &i.id) {
            Ok(()) => gone += 1,
            Err(e) => failed = Some(format!("recovered work `{}` could not be discarded: {e}", i.id)),
        }
    }
    failed.map_or(Ok(gone), Err)
}

fn remove(dir: &Path, id: &str) -> Result<(), String> {
    let _ = std::fs::remove_file(case_file(dir, id));
    std::fs::remove_file(info_file(dir, id)).map_err(|e| e.to_string())
}

// ---------------------------------------------------------------- named versions

#[derive(Clone, Debug, PartialEq)]
pub struct Version {
    pub name: String,
    pub note: String,
    pub at_ms: u64,
    pub case: Case,
}

#[derive(Serialize, Deserialize)]
struct IndexEntry {
    name: String,
    #[serde(default)]
    note: String,
    at_ms: u64,
    file: String,
}

/// The folder a case file's versions live in: `wing.fluidcraft.toml` → `wing.versions/`.
pub fn versions_dir(case_path: &Path) -> PathBuf {
    let name = case_path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let stem = name
        .strip_suffix(".fluidcraft.toml")
        .or_else(|| name.strip_suffix(".flowcraft.toml")) // rename-keep: case files from before the rename
        .or_else(|| name.strip_suffix(".toml"))
        .unwrap_or(&name);
    case_path.with_file_name(format!("{stem}.versions"))
}

fn slug(name: &str) -> String {
    let s: String = name.chars().map(|c| if c.is_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect();
    if s.is_empty() {
        "version".into()
    } else {
        s
    }
}

/// Write the versions next to the case file (replaces what is there).
pub fn save_versions(case_path: &Path, versions: &[Version]) -> Result<(), String> {
    let dir = versions_dir(case_path);
    if versions.is_empty() && !dir.exists() {
        return Ok(());
    }
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut index = vec![];
    let mut used = std::collections::HashSet::new();
    for v in versions {
        let mut file = format!("{}.fluidcraft.toml", slug(&v.name));
        let mut n = 2;
        while !used.insert(file.clone()) {
            file = format!("{}-{n}.fluidcraft.toml", slug(&v.name));
            n += 1;
        }
        let text = v.case.to_toml().map_err(|e| e.to_string())?;
        atomic_write(&dir.join(&file), text.as_bytes()).map_err(|e| e.to_string())?;
        index.push(IndexEntry { name: v.name.clone(), note: v.note.clone(), at_ms: v.at_ms, file });
    }
    // files of deleted versions go
    for e in std::fs::read_dir(&dir).into_iter().flatten().flatten() {
        let f = e.file_name().to_string_lossy().to_string();
        if f.ends_with(".fluidcraft.toml") && !used.contains(&f) {
            let _ = std::fs::remove_file(e.path());
        }
    }
    atomic_write(&dir.join("index.json"), serde_json::to_string_pretty(&index).unwrap_or_default().as_bytes()).map_err(|e| e.to_string())
}

/// Read the versions kept next to a case file (none when there are none).
pub fn load_versions(case_path: &Path) -> Result<Vec<Version>, String> {
    let dir = versions_dir(case_path);
    let Ok(text) = std::fs::read_to_string(dir.join("index.json")) else { return Ok(vec![]) };
    let index: Vec<IndexEntry> = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", dir.join("index.json").display()))?;
    index
        .into_iter()
        .map(|e| {
            let case = Case::load(&dir.join(&e.file)).map_err(|err| format!("{}: {err}", dir.join(&e.file).display()))?;
            Ok(Version { name: e.name, note: e.note, at_ms: e.at_ms, case })
        })
        .collect()
}

// ---------------------------------------------------------------- diff

/// The case as plain data, in the form of its file.
pub fn case_value(c: &Case) -> Value {
    c.to_toml().ok().and_then(|t| toml::from_str::<toml::Value>(&t).ok()).and_then(|v| serde_json::to_value(v).ok()).unwrap_or(Value::Null)
}

/// One difference between two cases.
#[derive(Clone, Debug, Serialize, PartialEq)]
pub struct Change {
    /// Where, e.g. "stopping/Max steps/steps" (objects in lists are named by their name).
    pub path: String,
    /// "changed", "added" or "removed".
    pub kind: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub from: Option<Value>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub to: Option<Value>,
}

/// Every difference from `a` to `b`, field by field.
pub fn diff(a: &Case, b: &Case) -> Vec<Change> {
    let mut out = vec![];
    diff_values(&case_value(a), &case_value(b), "", &mut out);
    out
}

fn join(path: &str, key: &str) -> String {
    if path.is_empty() {
        key.to_string()
    } else {
        format!("{path}/{key}")
    }
}

fn named(v: &[Value]) -> Option<Vec<(String, &Value)>> {
    let names: Option<Vec<_>> = v.iter().map(|x| x.get("name").and_then(Value::as_str).map(|n| (n.to_string(), x))).collect();
    let names = names?;
    let mut seen = std::collections::HashSet::new();
    names.iter().all(|(n, _)| seen.insert(n.clone())).then_some(names)
}

fn diff_values(a: &Value, b: &Value, path: &str, out: &mut Vec<Change>) {
    if a == b {
        return;
    }
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for (k, va) in x {
                match y.get(k) {
                    Some(vb) => diff_values(va, vb, &join(path, k), out),
                    None => out.push(Change { path: join(path, k), kind: "removed", from: Some(va.clone()), to: None }),
                }
            }
            for (k, vb) in y.iter().filter(|(k, _)| !x.contains_key(*k)) {
                out.push(Change { path: join(path, k), kind: "added", from: None, to: Some(vb.clone()) });
            }
        }
        (Value::Array(x), Value::Array(y)) => {
            if let (Some(nx), Some(ny)) = (named(x), named(y)) {
                for (n, va) in &nx {
                    match ny.iter().find(|(m, _)| m == n) {
                        Some((_, vb)) => diff_values(va, vb, &join(path, n), out),
                        None => out.push(Change { path: join(path, n), kind: "removed", from: Some((*va).clone()), to: None }),
                    }
                }
                for (n, vb) in ny.iter().filter(|(n, _)| !nx.iter().any(|(m, _)| m == n)) {
                    out.push(Change { path: join(path, n), kind: "added", from: None, to: Some((*vb).clone()) });
                }
            } else if x.len() == y.len() && x.iter().any(|v| v.is_object()) {
                for (i, (va, vb)) in x.iter().zip(y).enumerate() {
                    diff_values(va, vb, &join(path, &i.to_string()), out);
                }
            } else {
                out.push(Change { path: path.to_string(), kind: "changed", from: Some(a.clone()), to: Some(b.clone()) });
            }
        }
        _ => out.push(Change { path: path.to_string(), kind: "changed", from: Some(a.clone()), to: Some(b.clone()) }),
    }
}

/// A one-line summary of a change, for people.
pub fn describe(c: &Change) -> String {
    let short = |v: &Option<Value>| {
        let s = v.as_ref().map(|v| v.to_string()).unwrap_or_default();
        if s.len() > 60 {
            format!("{}…", &s[..s.char_indices().take_while(|(i, _)| *i < 57).last().map(|(i, c)| i + c.len_utf8()).unwrap_or(0)])
        } else {
            s
        }
    };
    match c.kind {
        "added" => format!("{}: added", c.path),
        "removed" => format!("{}: removed", c.path),
        _ => format!("{}: {} → {}", c.path, short(&c.from), short(&c.to)),
    }
}

/// The diff as the commands return it.
pub fn diff_json(a: &Case, b: &Case) -> Value {
    let changes = diff(a, b);
    json!({
        "same": changes.is_empty(),
        "count": changes.len(),
        "summary": changes.iter().map(describe).collect::<Vec<_>>(),
        "changes": changes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Its place can be taken: by a folder of its name, or on Windows by a program that has the old copy open.
    #[test]
    fn a_copy_that_finds_no_place_leaves_nothing_beside_it() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-no-place-{}", std::process::id()));
        let mut a = Autosave::new(dir.clone());
        std::fs::create_dir_all(a.case_file().join("in the way")).unwrap();
        assert!(a.write(&Case::default(), None, vec![], "case.set").is_err());
        assert_eq!(std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().path()).collect::<Vec<_>>(), [a.case_file()]);
        std::fs::remove_dir_all(a.case_file()).unwrap();
        assert!(a.write(&Case::default(), None, vec![], "case.set").unwrap(), "the next change writes it");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_process_ids_are_read_from_a_tasklist_listing() {
        let csv = "\"System Idle Process\",\"0\",\"Services\",\"0\",\"8 K\"\r\n\"System\",\"4\",\"Services\",\"0\",\"59,672 K\"\r\n\"a, b.exe\",\"1234\",\"Console\",\"1\",\"12 345 K\"\r\n";
        let mut pids: Vec<u32> = listed_pids(csv).into_iter().collect();
        pids.sort();
        assert_eq!(pids, [0, 4, 1234]);
        assert!(listed_pids("INFO: No tasks are running which match the specified criteria.").is_empty());
    }
}
