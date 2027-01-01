// SPDX-License-Identifier: AGPL-3.0-or-later
//! The runs of a case side by side: what each answered, and what was changed from one to the next.
//! One answer says little. A case is run to choose between two of something, or to see what a finer
//! mesh does to its answer, so a run is told beside the one before it. `results.list`,
//! `run.status` and Studio (the box above the tree, the Runs tab) all take it from here.

use crate::changes::{between, Bears, Changed, Shape};
use crate::commands::stl_part;
use crate::mesh::Digest;
use crate::report::StoredRun;
use crate::report_table::{answer, number, on_its_way, rows, rows_for, Answer, End, Row, Trend, FROM_SOLUTION};
use crate::run::Budget;
use crate::session::Session;
use crate::states::{Listing, Meant};
use crate::surface_reports::Slot;
use fluidcraft::case::{Case, MeshKind, ObjectList, PolySource, Report, ReportContext, ReportKind, RunKind, StopCriterion, StopKind};
use fluidcraft::parts::{Part, PartSource};
use fluidcraft::preflight::level_of;
use fluidcraft::reference::PartGeometry;
use fluidcraft_case::fsi::{ModalSpec, Structure};
use fluidcraft_case::restart::{write_atomic, RestartDir, RestartFile};
use fluidcraft_case::results::{self, RunManifest};
use fluidcraft_case::scene::{DerivedPart, FieldFunction};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, Weak};
use std::time::{Duration, Instant, SystemTime};

/// A run read for comparing: a stored one as its folder has it, or the session's own as far as it
/// has gone.
#[derive(Clone, Debug)]
pub struct CaseRun {
    /// Its number in the case's output folder.
    pub run: u32,
    pub folder: PathBuf,
    pub manifest: RunManifest,
    /// The case as it ran.
    pub case: Case,
    /// Its reports with their values.
    pub rows: Vec<Row>,
}

/// What the values of a run were read with, where some of its case's reports were made or changed after it: the reports,
/// and the objects that they are taken on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ReadWith {
    pub reports: ObjectList<Report>,
    pub derived_parts: ObjectList<DerivedPart>,
    pub field_functions: ObjectList<FieldFunction>,
}

impl ReadWith {
    pub(crate) fn of(case: &Case) -> ReadWith {
        ReadWith { reports: case.reports.clone(), derived_parts: case.derived_parts.clone(), field_functions: case.field_functions.clone() }
    }

    /// `case`, the one a run was made from, with these in place of its own.
    pub(crate) fn in_run(&self, case: &Case) -> Case {
        Case { reports: self.reports.clone(), derived_parts: self.derived_parts.clone(), field_functions: self.field_functions.clone(), ..case.clone() }
    }
}

/// A run in the table of the case's runs.
#[derive(Clone, Debug, Serialize)]
pub struct Line {
    pub run: u32,
    pub folder: PathBuf,
    /// "running", "finished", "stopped" or "failed".
    pub state: String,
    pub reason: Option<String>,
    pub started_ms: u64,
    /// How long it took, s; none while it goes, and for one that never ended.
    pub took_s: Option<f64>,
    pub steps: u64,
    /// It counts iterations.
    pub steady: bool,
    /// "Draft", "Standard" or "Final"; none with cells of the user's own.
    pub fidelity: Option<&'static str>,
    pub cells: Option<f64>,
    /// What a parameter study gave it in place of the case's own: "Inlet speed 12 m/s".
    #[serde(skip_serializing_if = "Option::is_none")]
    pub variant: Option<String>,
    pub answer: Option<Answer>,
    /// The run it is compared with.
    #[serde(flatten)]
    pub beside: Option<Beside>,
    /// Every report of the run, for a table with other columns.
    #[serde(skip)]
    pub rows: Vec<Row>,
}

impl Line {
    /// The report `name` as it stood in the run.
    pub fn of(&self, name: &str) -> Option<&Row> {
        self.rows.iter().find(|r| r.name == name)
    }

    /// What it was in the run this one is compared with.
    pub fn was(&self, name: &str) -> Option<&Was> {
        let b = self.beside.as_ref()?;
        b.was.iter().chain(&b.others).find(|w| w.report == name)
    }
}

/// A run beside an earlier one of the same case.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Beside {
    /// The earlier run.
    #[serde(rename = "compared_with_run")]
    pub before: u32,
    /// What was changed since then; empty when nothing was.
    pub changed: Vec<Changed>,
    /// The run went on from the state an earlier one had saved, instead of starting afresh.
    #[serde(rename = "went_on_from_an_earlier_run", skip_serializing_if = "std::ops::Not::not")]
    pub goes_on: bool,
    /// What the answer was then.
    pub was: Vec<Was>,
    /// What the other reports were then, for a table with other columns.
    #[serde(skip)]
    pub others: Vec<Was>,
    /// What to do before one of two designs is picked, where cells this large do not tell which is better.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub to_pick_one: Option<&'static str>,
}

/// What to do before one of two designs is picked by runs on larger cells than Final's: such cells can turn them round.
/// A car with a slant of 12.5° at its back has 6 % more drag than one with 25° at Standard, 11 % less at Final and a
/// fifth less in the wind tunnel (validation/fv-ahmed-body).
const PICK_ONE: &str = "To be sure which of the two is better, run both at Final";

/// What a report's value was in an earlier run.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Was {
    pub report: String,
    /// "1.039", "0.844 N"; of one that swings, its mean.
    pub value: String,
    /// How far the later run's value is from it: "+7.8 %", "+12 K", "the same". None where a share
    /// says nothing: a force about zero, or one that turned round.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub change: Option<String>,
}

impl Beside {
    /// What was changed, in a line with at most `most` changes: "Changed since run 3: Speed 20 →
    /// 25 m/s", "Nothing was changed since run 3".
    pub fn line(&self, most: usize) -> String {
        match (self.changed.is_empty(), self.goes_on) {
            (false, _) => format!("Changed since run {}: {}", self.before, crate::changes::line(&self.changed, most)),
            (true, true) => "It went on from where an earlier run ended".into(),
            (true, false) => format!("Nothing was changed since run {}", self.before),
        }
    }
}

// -------------------------------------------------------------------------- which runs

/// The files of a run folder that its values are read from.
const FILES: [&str; 3] = ["run.json", "samples.csv", "reports.csv"];

/// The size and time of each of [`FILES`] when the run was read, and the units its values are shown
/// in.
type Stamp = ([Option<(u64, SystemTime)>; 3], Units);

/// The changes of the preferred units so far, and the reports of the case with a display unit.
type Units = (u64, Vec<(String, String)>);

/// A line of the table, and the two runs it was made from.
struct KeptLine {
    run: Arc<CaseRun>,
    then: Option<Arc<CaseRun>>,
    line: Arc<Line>,
}

fn stamp(s: &Session, dir: &Path) -> Stamp {
    let files = FILES.map(|f| std::fs::metadata(dir.join(f)).ok().map(|m| (m.len(), m.modified().unwrap_or(SystemTime::UNIX_EPOCH))));
    let own = s.case.reports.iter().filter_map(|r| Some((r.name.clone(), r.display_unit.clone()?))).collect();
    (files, (fluidcraft_case::units::changes(), own))
}

/// The runs read so far: reading one takes a while, and a run that has ended does not change.
#[derive(Default)]
pub(crate) struct Read {
    runs: HashMap<PathBuf, (Stamp, Arc<CaseRun>)>,
    /// Their lines in the table, by the run and the one it stands beside.
    lines: HashMap<(PathBuf, Option<PathBuf>), KeptLine>,
    /// The name of the case file each run was started from.
    files: HashMap<PathBuf, Option<String>>,
    /// Whether each run is a variant of a study, with something else in it than the case had.
    variants: HashMap<PathBuf, bool>,
    /// The part whose digest was taken last, and the digest.
    shape: Option<(Weak<PartGeometry>, String)>,
    /// What the runs say of the mesh of the one shown ([`Session::own_mesh_study`]).
    pub(crate) study: Option<(ShownKey, Option<Arc<crate::meshstudy::MeshStudy>>)>,
    /// How the runs that a criterion ended did ([`Session::settled_like`]).
    ends: Option<(ShownKey, Arc<Vec<ItsEnd>>)>,
    /// The case's reports, by the case and its revision.
    reports: Option<((u64, u64), Arc<ReadWith>)>,
    /// What the flow that a run saved gives for the reports that came after it, where it was read for them ([`Reading`]), now or
    /// in an earlier session ([`ReadSince`]).
    from_flow: HashMap<ItsFlow, FromFlow>,
    /// Each run with those.
    later: HashMap<PathBuf, KeptLater>,
}

/// What the file of a run tells of its end: the iterations it took on that many cells, and why it stopped then.
struct ItsEnd {
    run: u32,
    folder: PathBuf,
    steps: usize,
    cells: f64,
    reason: String,
}

/// What the flow that a run saved is known by: the run's folder, when it was started and how far it had come. (Another run can have
/// the folder of one that was deleted, and a run can go on.)
type ItsFlow = (PathBuf, u64, u64);

/// Values worked out from the flow that a run saved, by what each is of ([`crate::surface_reports::Lacking::wanted`]).
type FromFlow = HashMap<(Slot, u64), f64>;

/// The file in a run's folder that keeps a [`FromFlow`] for the next session that has the case open.
const READ_SINCE: &str = "read_since.json";

/// What that file holds. Values that another version worked out are read again.
#[derive(Serialize, Deserialize)]
struct ReadSince {
    fluidcraft_version: String,
    started_ms: u64,
    steps: u64,
    /// None where the flow has no value.
    values: Vec<(Slot, u64, Option<f64>)>,
}

/// [`Later`], and what it was made from: the run as it is stored, the case's reports, and how many values were read from its flow.
struct KeptLater {
    run: Arc<CaseRun>,
    with: Arc<ReadWith>,
    values: Option<usize>,
    is: Arc<Later>,
}

/// A run and the reports that came after it.
struct Later {
    /// The run as the case's reports read it, where its flow was read for those that it was not made with.
    run: Option<Arc<CaseRun>>,
    /// The reports that it has no value of yet and can give one: those it was not made with, and those worked out in another way
    /// since.
    added: Vec<String>,
    changed: Vec<String>,
}

/// What the run whose answer a case shows is known by while nothing about it changes: the session's
/// run and what it did last (for a stored one, how many runs a study has come to), the case and its
/// revision (a changed report, other units).
pub(crate) type ShownKey = (u64, u64, u64, u64);

impl Session {
    /// The runs of this case, by number: those it made since it was made or opened, and those stored
    /// before in the folder of its file, or in one the case names by its full path. A run of another
    /// case file that writes to the same folder is not one of them, but one of a file that is gone
    /// is: the file was renamed. Cases without a file or a folder of their own all write to one
    /// folder, where only the runs this session made for the case are its own.
    pub fn runs_of_case(&self) -> Vec<(u32, PathBuf)> {
        let output = self.output_dir();
        let mut runs = results::list(&output);
        // whether this session made the run in `d` for this case; none when it did not make it
        let all = self.all_made();
        let made = |d: &PathBuf| {
            let mut of = all.iter().filter(|(_, dir)| dir == d).peekable();
            of.peek().is_some().then(|| of.any(|(case, _)| *case == self.case_no))
        };
        let Some(file) = self.case_path.as_deref() else {
            let own_folder = self.case.tunnel.out.is_absolute();
            runs.retain(|(_, d)| made(d).unwrap_or(own_folder));
            return runs;
        };
        let name = file_name(file);
        let along = results::along(&output);
        let Ok(mut read) = self.runs_read.lock() else { return runs };
        runs.retain(|(n, d)| {
            if made(d) == Some(true) || along.iter().any(|a| a.run == *n && Some(&a.case) == name.as_ref()) {
                return true;
            }
            // one that went along with another case, or was started from its file
            let other = read.files.entry(d.clone()).or_insert_with(|| results::read_manifest(d).ok().and_then(|m| file_name(m.case_file.as_deref()?)));
            match other {
                Some(other) => Some(&*other) == name.as_ref() || !file.with_file_name(other).is_file(),
                None => made(d).is_none() && !along.iter().any(|a| a.run == *n && a.folder.is_some()),
            }
        });
        runs
    }

    /// The folders of the runs made here, each with the case it is of: the session's own, and those
    /// its study has made.
    pub(crate) fn all_made(&self) -> Vec<(u64, PathBuf)> {
        self.made_runs.iter().cloned().chain(self.study.iter().flat_map(|h| h.made())).collect()
    }

    /// The case's newest run in its output folder ([`Session::runs_of_case`]): one of the case as it
    /// was, not one a study made with something else in it, where there is one.
    pub fn newest_run(&self) -> Option<(u32, PathBuf)> {
        self.runs_newest_first().into_iter().next()
    }

    /// The runs of this case in the order its solution is looked for in them: those of the case as it
    /// was, the newest first, and after them those a study made with something else in them. The
    /// answer, the pictures and the plots of a case opened again are then all of the same run.
    pub fn runs_newest_first(&self) -> Vec<(u32, PathBuf)> {
        let mut runs = self.runs_of_case();
        runs.reverse();
        runs.sort_by_cached_key(|r| self.is_variant(&r.1));
        runs
    }

    /// The newest steady run of the case that ended once its answer had settled, on about `cells` cells and solved as `case` is:
    /// this one, or this one at another fidelity. Its number, and the iterations it took: a run of `case` likely takes about as
    /// many, whatever else was changed.
    pub(crate) fn settled_like(&self, case: &Case, cells: usize) -> Option<(u32, usize)> {
        let settling = |reason: &str| {
            let it = |c: &StopCriterion| c.enabled && matches!(c.kind, StopKind::Asymptotic { .. }) && reason.split(" and ").any(|r| r == c.name);
            case.stopping.iter().any(it)
        };
        // (where a run goes and on how many threads makes it faster, not shorter)
        let numerics = |c: &Case| {
            let mut n = c.solver.numerics.clone();
            (n.device, n.threads) = (None, None);
            n
        };
        let alike = |c: &Case| c.solver.method == case.solver.method && c.stopping == case.stopping && numerics(c) == numerics(case);
        let near = |n: f64| (1.0 / 1.5..1.5).contains(&(n / cells.max(1) as f64));
        let ends = self.ends();
        let mut of = ends.iter().filter(|e| near(e.cells) && settling(&e.reason));
        of.find(|e| stored(self, e.run, &e.folder).is_ok_and(|r| alike(&r.case))).map(|e| (e.run, e.steps))
    }

    /// The case's runs that a criterion ended, as their files tell, in the order of [`Session::runs_newest_first`]: kept until
    /// something changes, and while a run goes, since Studio asks in every frame.
    fn ends(&self) -> Arc<Vec<ItsEnd>> {
        let key = self.shown_key();
        if let Some((_, ends)) = self.runs_read.lock().ok().and_then(|r| r.ends.clone()).filter(|(k, _)| key.map_or(k.2 == self.case_no, |key| *k == key)) {
            return ends;
        }
        let Some(key) = key else { return Arc::default() };
        let of = |(run, folder): (u32, PathBuf)| {
            let m = results::read_manifest(&folder).ok().filter(|m| m.state == "finished" && (m.resumed_from.is_none() || m.whole))?;
            Some(ItsEnd { run, steps: m.steps as usize, cells: cells_said(&m.summary)?, reason: m.reason?, folder })
        };
        let ends: Arc<Vec<ItsEnd>> = Arc::new(self.runs_newest_first().into_iter().filter_map(of).collect());
        if let Ok(mut read) = self.runs_read.lock() {
            read.ends = Some((key, ends.clone()));
        }
        ends
    }

    /// The [`ShownKey`] of the case; none while its run goes.
    pub(crate) fn shown_key(&self) -> Option<ShownKey> {
        let did = match &self.run {
            Some(r) => r.progress(|p| (!p.state.active()).then_some(p.seq))?,
            None => self.study.as_ref().map_or(0, |h| h.progress(|p| p.outcomes.len() as u64)),
        };
        Some((self.run_id, did, self.case_no, self.revision()))
    }

    /// The saved states in the case's output folder. The run meant where none is named is the first
    /// of [`Session::runs_newest_first`] that saved any, and never another case's.
    pub fn saved_states(&self) -> Result<Listing, String> {
        let mut l = crate::states::list(&self.output_dir())?;
        let own = self.runs_newest_first().into_iter().map(|r| r.0).find(|n| l.states.iter().any(|s| s.run == Some(*n)));
        l.meant = match own {
            Some(n) => Meant::Run(n),
            None if l.states.iter().any(|s| s.run.is_some()) => Meant::NotOne,
            None => Meant::Newest,
        };
        Ok(l)
    }

    /// The case has the set-up of its run `run` now: when a study made that one, it is the case's
    /// own from here on.
    pub(crate) fn no_variant(&mut self, run: u32) {
        let Some((_, dir)) = self.runs_of_case().into_iter().find(|r| r.0 == run) else { return };
        if self.is_variant(&dir) && results::no_variant(&dir).is_ok() {
            if let Ok(mut read) = self.runs_read.lock() {
                read.variants.remove(&dir);
            }
        }
    }

    /// Whether the run in `dir` is one a study made with something else in it than the case had.
    pub(crate) fn is_variant(&self, dir: &Path) -> bool {
        let Ok(mut read) = self.runs_read.lock() else { return false };
        *read.variants.entry(dir.to_path_buf()).or_insert_with(|| results::read_manifest(dir).is_ok_and(|m| m.variant.is_some()))
    }

    /// What a run of the case as it is now would read from files.
    pub(crate) fn files(&self) -> Files {
        Files { shape: self.shape(), others: other_files(&self.case) }
    }

    /// The digest of the case's part as it is now ([`RunManifest::shape`]); none without a part.
    fn shape(&self) -> Option<String> {
        let part = self.part_geometry()?;
        let mut read = self.runs_read.lock().ok()?;
        if let Some((_, d)) = read.shape.as_ref().filter(|(p, _)| p.upgrade().is_some_and(|p| Arc::ptr_eq(&p, &part))) {
            return Some(d.clone());
        }
        let digest = crate::mesh::Digest::default().tris(&part.tris).tag();
        read.shape = Some((Arc::downgrade(&part), digest.clone()));
        Some(digest)
    }

    /// List `runs` with the case file `to` ([`results::go_along`]): the case opened from it finds them.
    pub(crate) fn list_runs_with(&self, runs: &[(u32, PathBuf)], to: &Path) -> Result<(), String> {
        let Some(name) = file_name(to).filter(|_| !runs.is_empty()) else { return Ok(()) };
        let folders: Vec<PathBuf> = runs.iter().map(|r| crate::session::absolute(&r.1)).collect();
        results::go_along(&self.output_dir_of(Some(to)), &name, &folders).map_err(|e| format!("the runs made so far could not be listed with the case: {e}"))
    }

    /// The case has got the file it is in now, and `runs`, which were its own, go with it. The
    /// session's run is called what the case's folder calls it from here on.
    pub(crate) fn take_runs(&mut self, runs: &[(u32, PathBuf)]) -> Result<(), String> {
        let Some(file) = self.case_path.clone().filter(|_| !runs.is_empty()) else { return Ok(()) };
        self.list_runs_with(runs, &file)?;
        self.made_runs.extend(runs.iter().map(|r| (self.case_no, crate::session::absolute(&r.1))));
        if let Some(dir) = self.run_dir.as_deref().map(crate::session::absolute) {
            self.run_no = results::list(&self.output_dir()).into_iter().find(|r| r.1 == dir).map(|r| r.0);
            self.run_dir = Some(dir);
        }
        Ok(())
    }
}

pub(crate) fn file_name(p: &Path) -> Option<String> {
    Some(p.file_name()?.to_string_lossy().into_owned())
}

// -------------------------------------------------------------------------- what a run reads

/// The digests of what a run read from files. A file can hold something else later under the same name, and the same thing
/// can go by another one.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub(crate) struct Files {
    /// That of its part ([`RunManifest::shape`]).
    pub(crate) shape: Option<String>,
    /// Those of the others, by what they are to the case ([`RunManifest::files`]).
    pub(crate) others: BTreeMap<String, String>,
}

impl Files {
    pub(crate) fn of(m: &RunManifest) -> Files {
        Files { shape: m.shape.clone(), others: m.files.clone() }
    }

    /// Whether a run that read `self` is known to have read all that is in `now`, as it is there.
    fn had(&self, now: &Files) -> bool {
        self.shape == now.shape && now.others.iter().all(|(name, d)| self.others.get(name) == Some(d))
    }
}

/// The digests of what a run of `case` reads from files besides its part: its mesh, and the tables, the profiles and the
/// modes that its set-up names. (The lattice solver reads none of them.)
pub(crate) fn other_files(case: &Case) -> BTreeMap<String, String> {
    if !case.solver.method.is_fv() {
        return BTreeMap::new();
    }
    let mut all: BTreeMap<String, BTreeMap<PathBuf, String>> = BTreeMap::new();
    let mut add = |what: &str, path: &Path, files: Vec<PathBuf>| {
        if let (Some(name), Some(d)) = (file_name(path), contents(files)) {
            all.entry(format!("{what} \"{name}\"")).or_default().insert(path.into(), d);
        }
    };
    if let Some(MeshKind::Polyhedral { source: PolySource::File { path, .. } }) = case.active_mesh().map(|m| &m.kind) {
        add("Mesh", path, crate::mesh::files_of(path));
    }
    let boundaries = || case.setup.regions.iter().flat_map(|r| r.boundaries.iter());
    for p in boundaries().filter_map(|b| b.profile.as_ref()) {
        add("Profile", &p.file, vec![p.file.clone()]);
    }
    for f in case.setup.fsi.iter() {
        if let Structure::Modal(ModalSpec { file: Some(file), .. }) = &f.structure {
            add("Modes", file, vec![file.clone()]);
        }
    }
    for t in boundaries().flat_map(|b| b.table_names()).filter_map(|n| case.tables.by_name(n)) {
        let mut d = Digest::default();
        d.json(&t.columns);
        t.rows.iter().flatten().for_each(|v| _ = d.f64(*v));
        all.entry(format!("Table \"{}\"", t.name)).or_default().insert(PathBuf::new(), d.tag());
    }
    // (two files with one name, in two folders: a change of either of them counts)
    all.into_iter().map(|(name, files)| (name, files.into_values().collect::<Vec<_>>().join("+"))).collect()
}

/// The digest of what is in `files`; none when there is none of them. Kept until one of them is written again: a mesh can be
/// some gigabytes.
fn contents(files: Vec<PathBuf>) -> Option<String> {
    /// The size and the time of each file.
    type Written = Vec<Option<(u64, SystemTime)>>;
    static KEPT: Mutex<BTreeMap<Vec<PathBuf>, (Written, String)>> = Mutex::new(BTreeMap::new());
    let of = |f: &PathBuf| std::fs::metadata(f).ok().filter(|m| m.is_file()).map(|m| (m.len(), m.modified().unwrap_or(SystemTime::UNIX_EPOCH)));
    let written: Written = files.iter().map(of).collect();
    if written.iter().all(Option::is_none) {
        return None;
    }
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, d)) = kept.get(&files).filter(|(w, _)| *w == written) {
        return Some(d.clone());
    }
    let (mut d, mut part) = (Digest::default(), vec![0; 1 << 20]);
    for f in files.iter().zip(&written).filter_map(|(f, w)| w.is_some().then_some(f)) {
        let mut f = std::fs::File::open(f).ok()?;
        loop {
            match f.read(&mut part).ok()? {
                0 => break,
                n => d.bytes(&part[..n]),
            };
        }
        d.word(0);
    }
    kept.insert(files, (written, d.tag()));
    Some(d.tag())
}

/// What was changed from one case to a later one, each with what it read from files ([`between`]).
pub(crate) fn changed((before, had): (&Case, &Files), (after, has): (&Case, &Files), reports: &[&str]) -> Vec<Changed> {
    let another = had.others.iter().filter(|(name, d)| has.others.get(*name).is_some_and(|now| now != *d));
    let told = another.map(|(name, _)| Changed::said(format!("{name}: other contents than before, under the same name")));
    told.chain(between(before, after, shape_of(had.shape.as_deref(), has.shape.as_deref()), reports)).collect()
}

/// Have the case of a stored run use the files the session's case has, when its folder has been moved or copied since
/// the run ([`Case::move_with`]).
pub(crate) fn move_with_the_case(s: &Session, st: &mut StoredRun) {
    moved_since(s, &mut st.case, st.manifest.case_file.as_deref());
}

/// The same for `case` alone, read from the file `file`, where that is the copy that a run of the session's case has kept.
pub(crate) fn move_a_copy(s: &Session, case: &mut Case, file: &Path) {
    let folder = crate::session::absolute(file).parent().map(Path::to_path_buf);
    let Some((_, dir)) = s.runs_of_case().into_iter().find(|(_, dir)| folder.as_ref() == Some(&crate::session::absolute(dir))) else { return };
    // (the run lies among the results of its case; read from there, the copy has a folder for results of its own)
    case.tunnel.out = s.case.tunnel.out.clone();
    let then = results::read_manifest(&dir).ok().and_then(|m| m.case_file);
    moved_since(s, case, then.as_deref());
}

/// Have `case`, as it was when its file was `then`, use the files that the session's case has where its file is now.
fn moved_since(s: &Session, case: &mut Case, then: Option<&Path>) {
    let folder = |file: Option<&Path>| Some(crate::session::absolute(file?).parent()?.to_path_buf());
    let (Some(then), Some(now)) = (folder(then), folder(s.case_path.as_deref())) else { return };
    if then != now {
        case.move_with(&s.case, &then, &now);
    }
}

/// Whether the files that the parts of `case`, a stored run's, are read from hold other shapes now than the run had, whose
/// digest `had` is ([`RunManifest::shape`]). Not when that cannot be told: the run kept none, or a file is gone.
pub(crate) fn parts_changed_since(case: &Case, had: Option<&str>) -> bool {
    let now = || Some(crate::mesh::Digest::default().tris(&crate::session::case_part_geometry(case)?.tris).tag());
    had.is_some() && shape_of(had, now().as_deref()) == Shape::Another
}

/// Run `run` in the folder `dir`, read from there or, when it has not changed since, kept from the
/// last time. The reports that the case still has are shown in the units they have there now, so that
/// the runs can stand beside each other.
pub fn stored(s: &Session, run: u32, dir: &Path) -> Result<Arc<CaseRun>, String> {
    let now = stamp(s, dir);
    let kept = |r: &Read| r.runs.get(dir).filter(|(was, r)| *was == now && r.run == run).map(|x| x.1.clone());
    if let Some(r) = s.runs_read.lock().ok().and_then(|r| kept(&r)) {
        return Ok(r);
    }
    let mut st = StoredRun::load(dir)?;
    move_with_the_case(s, &mut st);
    for r in &mut st.case.reports.0 {
        if let Some(now) = s.case.reports.by_name(&r.name).filter(|now| now.unit() == r.unit()) {
            r.display_unit = now.display_unit.clone();
        }
    }
    let reports = st.case.reports_with_parameters();
    let rows = rows(&reports, &st.samples, st.ctx.as_ref(), &format!("run {run}"), End::of_stored(&st.case, &st.manifest));
    let r = Arc::new(CaseRun { run, folder: dir.to_path_buf(), manifest: st.manifest, case: st.case, rows });
    let before = r.read_before();
    if let Ok(mut read) = s.runs_read.lock() {
        read.runs.insert(dir.to_path_buf(), (now, r.clone()));
        if let Some(before) = before {
            read.from_flow.entry(r.its_flow()).or_insert(before);
        }
    }
    Ok(r)
}

/// The session's own run as far as it has gone, with the case's reports as they are now; none when
/// it has none, or one that is not saved.
pub fn own(s: &Session) -> Option<CaseRun> {
    let folder = s.run_dir.clone()?;
    let manifest = results::read_manifest(&folder).ok()?;
    live(s, folder, manifest)
}

/// The run of a session that saves none, as [`own`] gives one that is saved: number 0, without a
/// folder.
pub(crate) fn unsaved(s: &Session) -> Option<CaseRun> {
    let run = live(s, PathBuf::new(), RunManifest::new(0, ""))?;
    Some(CaseRun { run: 0, ..run })
}

fn live(s: &Session, folder: PathBuf, mut manifest: RunManifest) -> Option<CaseRun> {
    let live = s.run.as_ref()?;
    let rows = live.progress(|p| {
        manifest.steps = p.step as u64;
        // (its file is written when it starts and ends)
        if p.state.active() {
            (manifest.state, manifest.finished_ms) = ("running".into(), None);
        } else if manifest.state == "running" {
            manifest.state = format!("{:?}", p.state).to_lowercase();
            manifest.finished_ms = Some(manifest.started_ms + (1000.0 * p.elapsed_s) as u64);
        }
        if !p.summary.is_empty() {
            manifest.summary = p.summary.clone();
        }
        manifest.energy_spot = p.energy_spot.clone();
        crate::report_table::run_rows(s, &live.spec, p)
    });
    let mut case = s.case_at_run.clone()?;
    case.reports = s.case_of_run().into_owned().reports;
    Some(CaseRun { run: s.run_number() as u32, folder, manifest, case, rows })
}

// ------------------------------------------------------------------------ side by side

/// The stopping criterion that ended the run `m` of the case `then`, by name, where the case is `now` and has it as it was:
/// a run that went on from there would end at once. (Those that end a run together have their names joined. A limit on the
/// time it takes begins afresh.)
pub(crate) fn ended_by(m: &RunManifest, then: &Case, now: &Case) -> Option<String> {
    let has = |name: &str| {
        let it = now.stopping.by_name(name).filter(|c| c.enabled && !matches!(c.kind, StopKind::WallTime { .. }));
        it.is_some_and(|c| then.stopping.by_name(name) == Some(c))
    };
    let by = m.reason.as_ref().filter(|_| m.state == "finished")?;
    (has(by) || by.split(" and ").all(has)).then(|| by.clone())
}

/// Whether a run of the session's case goes on past `step`, if nothing but the limits among its stopping criteria ends it.
fn may_pass(s: &Session, step: u64) -> bool {
    crate::cost::limits(&s.case, s.part_size()).iter().all(|(_, end)| *end as u64 > step)
}

/// `reports`, and those that end a run of `case`.
pub(crate) fn watched<'a>(case: &'a Case, reports: &[&'a str]) -> Vec<&'a str> {
    let end = case.stopping.iter().filter(|c| c.enabled).filter_map(|c| c.kind.report());
    reports.iter().copied().chain(end).collect()
}

impl CaseRun {
    /// It has all its values from the start of its flow: it began there, or took along those of the run it went on from.
    pub(crate) fn whole(&self) -> bool {
        self.manifest.resumed_from.is_none() || self.manifest.whole
    }

    /// A steady run whose values had settled when it ended: it has its answer, whatever ended it.
    pub(crate) fn settled(&self) -> bool {
        let judged = self.rows.iter().any(|r| r.trend.is_some());
        self.case.solver.method.run_kind() == RunKind::Steady && judged && !self.rows.iter().any(on_its_way)
    }

    /// It came as far as the stopping criteria of the session's case take it: it was not ended by a fault, by a stop, or by the
    /// steps it was asked to do where they let it go on. A steady run that had settled has come far enough either way.
    pub(crate) fn came_far_enough(&self, s: &Session) -> bool {
        let m = &self.manifest;
        let steady = self.case.solver.method.run_kind() == RunKind::Steady;
        let by_itself = !m.reason.as_deref().is_some_and(Budget::gave);
        m.state == "finished" && (by_itself || steady && (self.settled() || !may_pass(s, m.steps)))
    }

    /// Whether the flow it ended with is what its values are of, so that a report made since has in that flow the value that the
    /// run would have given it. The values of a flow that swings are means, and only its last moment is saved.
    fn stands_still(&self) -> bool {
        self.case.solver.method.run_kind() == RunKind::Steady && !self.rows.iter().any(|r| r.trend == Some(Trend::Swings))
    }

    /// Whether the run, made once more, would give each report that `case` has the value that [`CaseRun::read_for`] finds in
    /// what this one saved, also a report that was made or changed since. `now` has the values of those that need no run.
    pub(crate) fn can_be_read_for(&self, case: &Case, now: Option<ReportContext>) -> bool {
        let Some(mut st) = self.stands_still().then(|| StoredRun::load(&self.folder).ok()).flatten() else { return false };
        st.follow(case);
        let rows = rows_for(case, now, &st);
        case.reports.iter().filter(|r| r.needs_run()).all(|r| given(&case.reports, &rows, r, 0))
    }

    /// The run with the reports that `case` has now. One that was made or changed since has its value in the flow that the run
    /// ended with.
    pub(crate) fn read_for(&self, case: &Case, now: Option<ReportContext>) -> Option<CaseRun> {
        let st = StoredRun::load(&self.folder).ok()?.read_by(case);
        Some(CaseRun { case: self.with_reports_of(case), rows: rows_for(case, now, &st), ..self.clone() })
    }

    /// The case it was made from with the reports of `case`, and what those are taken on. What they go by besides is the run's
    /// own: a parameter has the value that it had then.
    fn with_reports_of(&self, case: &Case) -> Case {
        let mut own = ReadWith::of(&case.as_run(&self.case)).in_run(&self.case);
        let later: Vec<_> = case.parameters.iter().filter(|p| own.parameters.by_name(&p.name).is_none()).cloned().collect();
        own.parameters.0.extend(later);
        own
    }

    /// Those of `reports` that `case`, which has `files`, works out in another way than the run did: at another point, by another
    /// formula.
    pub(crate) fn worked_out_otherwise(&self, case: &Case, files: &Files, reports: &[&str]) -> Vec<String> {
        let told = |reports: &[&str]| self.changed_in(case, files, reports).len();
        let others = told(&[]);
        if told(reports) == others {
            return vec![];
        }
        reports.iter().filter(|r| told(&[**r]) > others).map(|r| r.to_string()).collect()
    }

    /// The run and the reports of `case` that came after it. `read` has what its flow was read for so far, none where it was not
    /// asked for.
    fn later(&self, case: &Case, read: Option<&FromFlow>) -> Later {
        let mut later = Later { run: None, added: vec![], changed: vec![] };
        let now = self.with_reports_of(case);
        if !self.stands_still() || !self.counts() || ReadWith::of(&now) == ReadWith::of(&self.case) {
            return later;
        }
        let has = |n: &str| self.rows.iter().any(|x| x.name == n && value(x).is_some());
        let (had, added): (Vec<&str>, Vec<&str>) = now.reports.iter().filter(|r| r.needs_run()).map(|r| r.name.as_str()).partition(|n| has(n));
        let changed = self.worked_out_otherwise(&now, &Files::of(&self.manifest), &had);
        let Some(mut st) = (!added.is_empty() || !changed.is_empty()).then(|| StoredRun::load(&self.folder).ok()).flatten() else { return later };
        st.follow(&now);
        if let Some((read, (lacking, _))) = read.zip(st.lacking(&now)) {
            st.give(lacking.wanted().into_iter().filter_map(|w| Some((w.0, *read.get(&w)?))).collect());
        }
        let mut rows = rows_for(&now, None, &st);
        let given: HashSet<String> = now.reports.iter().filter(|r| !r.needs_run() || given(&now.reports, &rows, r, 0)).map(|r| r.name.clone()).collect();
        // (once it was asked for, only those that wait for its flow)
        let to_read = |n: &str| given.contains(n) && (read.is_none() || rows.iter().any(|x| x.name == n && x.latest.is_none()));
        later.added = added.into_iter().filter(|n| to_read(n)).map(str::to_string).collect();
        later.changed = changed.into_iter().filter(|n| to_read(n)).collect();
        if read.is_some() {
            rows.retain(|x| given.contains(&x.name));
            // (one that the case has no more)
            rows.extend(self.rows.iter().filter(|x| now.reports.by_name(&x.name).is_none()).cloned());
            later.run = Some(Arc::new(CaseRun { case: now, rows, ..self.clone() }));
        }
        later
    }

    /// What the flow it saved gives for the reports of `case` that it has no values of. (Not a number for all of them when that
    /// flow cannot be read.)
    fn its_flow_gives(&self, case: &Case) -> FromFlow {
        let now = self.with_reports_of(case);
        let st = StoredRun::load(&self.folder).ok().map(|mut st| {
            st.follow(&now);
            st
        });
        let Some((lacking, file)) = st.and_then(|st| st.lacking(&now)) else { return FromFlow::new() };
        let wanted = lacking.wanted();
        match crate::fields::read_post(&file) {
            Ok(saved) => wanted.into_iter().zip(lacking.from(&saved)).map(|(w, (_, v))| (w, v)).collect(),
            Err(_) => wanted.into_iter().map(|w| (w, f64::NAN)).collect(),
        }
    }

    /// Whether it has a value of each report of `case`.
    pub(crate) fn has_all_of(&self, case: &Case) -> bool {
        case.reports.iter().filter(|x| x.needs_run()).all(|x| self.rows.iter().any(|y| y.name == x.name && value(y).is_some()))
    }

    /// The restart file that a run of the session's case, which has `files`, goes on from to end where one made from the start
    /// does: this run had the same set-up, and it was stopped, was cut off, or came to a limit that the case has further on now.
    /// What the values of `reports` are worked out with counts as a part of the set-up, as in [`CaseRun::had`].
    pub(crate) fn left_off(&self, s: &Session, files: &Files, reports: &[&str]) -> Option<RestartFile> {
        let m = &self.manifest;
        let sound = m.state != "failed" && m.energy_spot.is_none() && self.whole();
        if !sound || !self.set_up_as(&s.case, files, reports) || ended_by(m, &self.case, &s.case).is_some() {
            return None;
        }
        self.restarts().list().pop().filter(|last| may_pass(s, last.step))
    }

    fn its_flow(&self) -> ItsFlow {
        (self.folder.clone(), self.manifest.started_ms, self.manifest.steps)
    }

    /// What was read from its flow in an earlier session.
    fn read_before(&self) -> Option<FromFlow> {
        let kept: ReadSince = serde_json::from_slice(&std::fs::read(self.folder.join(READ_SINCE)).ok()?).ok()?;
        let same = kept.fluidcraft_version == env!("CARGO_PKG_VERSION") && (kept.started_ms, kept.steps) == (self.manifest.started_ms, self.manifest.steps);
        same.then(|| kept.values.into_iter().map(|(slot, of, v)| ((slot, of), v.unwrap_or(f64::NAN))).collect())
    }

    /// Keep `values`, all that was read from its flow, for [`CaseRun::read_before`]. (In a folder that takes no files they are
    /// read again in the next session.)
    fn keep(&self, values: &FromFlow) {
        let mut values: Vec<_> = values.iter().map(|((slot, of), v)| (*slot, *of, Some(*v).filter(|v| v.is_finite()))).collect();
        values.sort_by_key(|(slot, of, _)| (slot.key(), *of));
        let kept = ReadSince { fluidcraft_version: env!("CARGO_PKG_VERSION").into(), started_ms: self.manifest.started_ms, steps: self.manifest.steps, values };
        let _ = write_atomic(&self.folder.join(READ_SINCE), &serde_json::to_vec(&kept).unwrap_or_default());
    }

    /// Its restart files.
    pub(crate) fn restarts(&self) -> RestartDir {
        RestartDir::new(self.folder.join("restart"), 1)
    }

    /// It ended, not by a fault and with a flow that can be: its values can stand beside another run's.
    pub(crate) fn counts(&self) -> bool {
        let m = &self.manifest;
        matches!(m.state.as_str(), "finished" | "stopped") && m.energy_spot.is_none() && self.rows.iter().any(|r| r.step.is_some() && r.latest.is_some())
    }

    pub fn answer(&self) -> Option<Answer> {
        answer(&self.case, &self.rows, self.manifest.finished_ms.is_none(), self.manifest.energy_spot.as_ref())
    }

    /// The reports its answer is made of.
    pub(crate) fn answered(&self) -> Vec<String> {
        self.answer().into_iter().flat_map(|a| a.values).map(|f| f.report).collect()
    }

    /// Whether it was made with the set-up of `case`, which has `files`; what the values of `reports` are worked out with counts
    /// as a part of it, and so does what those that end the run are.
    pub(crate) fn had(&self, case: &Case, files: &Files, reports: &[&str]) -> bool {
        self.set_up_as(case, files, reports) && (self.ends_as_with(case) || self.changed_in(case, files, &watched(case, reports)).is_empty())
    }

    /// [`CaseRun::had`], but for when a run ends.
    fn set_up_as(&self, case: &Case, files: &Files, reports: &[&str]) -> bool {
        // (what it read has to be known: a file may hold another part, or another mesh, than when it ran)
        let known = Files::of(&self.manifest).had(files);
        known && self.changed_in(case, files, &watched(case, reports)).iter().all(|c| c.bears == Bears::Length)
    }

    /// What was changed from the case as it ran to `case`, which has `files` ([`changed`]).
    pub(crate) fn changed_in(&self, case: &Case, files: &Files, reports: &[&str]) -> Vec<Changed> {
        changed((&self.case, &Files::of(&self.manifest)), (case, files), reports)
    }

    /// It has the answer that the criteria of `case` give too: they are the ones it had, but for limits that it did not
    /// come to. A run that settled after 900 iterations is the same with 2000 of them at most and with 4000. A steady
    /// one that had settled when its limit ended it, or some iterations later, needs no longer one either.
    fn ends_as_with(&self, case: &Case) -> bool {
        let (done, went) = (self.settled(), self.manifest.steps);
        let no_matter = |x: &StopCriterion, its_own: bool| match x.kind {
            StopKind::Steps { steps } => steps as u64 > went || done && (its_own || steps as u64 == went),
            StopKind::PhysicalTime { seconds } => seconds > self.manifest.time,
            _ => false,
        };
        let (then, now) = (&self.case.stopping, &case.stopping);
        then.iter().filter(|x| !now.iter().any(|y| y == *x)).all(|x| no_matter(x, true)) && now.iter().filter(|x| !then.iter().any(|y| y == *x)).all(|x| no_matter(x, false))
    }

    /// Whether what the checks found of it holds for the session's case: nothing but when it stops was
    /// changed since. (The checks read the solver's settings and the reports too. They look at the flow, so they stay when
    /// a point or a plane that a report is taken on is moved, as those of the session's own run do.)
    pub(crate) fn checks_hold(&self, s: &Session) -> bool {
        let mut now = s.case.clone();
        (now.derived_parts, now.field_functions) = (self.case.derived_parts.clone(), self.case.field_functions.clone());
        let names: Vec<&str> = s.case.reports.iter().map(|r| r.name.as_str()).collect();
        self.changed_in(&now, &s.files(), &names).iter().all(|c| c.bears == Bears::Length)
    }

    /// This version of FluidCraft made it, so a new run of the same would find what it did.
    pub(crate) fn of_this_version(&self) -> bool {
        self.manifest.fluidcraft_version == env!("CARGO_PKG_VERSION")
    }

    /// The cells of its mesh, as it said when it started.
    pub fn cells(&self) -> Option<f64> {
        cells_said(&self.manifest.summary)
    }

    /// What was changed from the run `then` to this one ([`changed`]), another version of FluidCraft too: it may make another
    /// mesh, or solve the flow in another way.
    pub(crate) fn changed_since(&self, then: &CaseRun, reports: &[&str]) -> Vec<Changed> {
        let mut all = changed((&then.case, &Files::of(&then.manifest)), (&self.case, &Files::of(&self.manifest)), reports);
        let [was, is] = [then, self].map(|r| r.manifest.fluidcraft_version.as_str());
        if was != is && !was.is_empty() && !is.is_empty() {
            all.push(Changed::new("FluidCraft", was, is));
        }
        all
    }

    /// This run beside `then`, an earlier one: what was changed, and what its answer was.
    pub fn beside(&self, then: &CaseRun) -> Beside {
        let found = self.answered();
        let names: Vec<&str> = found.iter().map(String::as_str).collect();
        let shapes = shape_of(then.manifest.shape.as_deref(), self.manifest.shape.as_deref());
        let unsure = another_design(&then.case, &self.case, shapes) && (on_large_cells(&then.case) || on_large_cells(&self.case));
        Beside {
            before: then.run,
            changed: self.changed_since(then, &names),
            goes_on: self.manifest.resumed_from.is_some(),
            to_pick_one: (unsure && self.counts()).then_some(PICK_ONE),
            // (how far the values of a wrong flow are from another run's says nothing)
            was: if self.manifest.energy_spot.is_some() { vec![] } else { were(&self.rows, then, names.iter().copied()) },
            others: if self.manifest.energy_spot.is_some() { vec![] } else { were(&self.rows, then, self.rows.iter().map(|r| r.name.as_str()).filter(|n| !names.contains(n))) },
        }
    }

    /// The run in the table, beside `then`.
    pub fn line(&self, then: Option<&CaseRun>) -> Line {
        let m = &self.manifest;
        Line {
            run: self.run,
            folder: self.folder.clone(),
            state: m.state.clone(),
            reason: m.reason.clone(),
            started_ms: m.started_ms,
            took_s: m.finished_ms.map(|t| t.saturating_sub(m.started_ms) as f64 / 1000.0),
            steps: m.steps,
            steady: crate::fv::steady_of(&m.summary),
            fidelity: level_of(&self.case).map(|l| l.label()),
            cells: self.cells(),
            variant: m.variant.clone(),
            answer: self.answer(),
            beside: then.map(|t| self.beside(t)),
            rows: self.rows.clone(),
        }
    }
}

/// Whether report `r` of `reports` has the value that the run would give it, `rows` being those of the stored run: from the run
/// itself, or from the flow it ended with, which has no mean over some time of a report made since.
fn given(reports: &ObjectList<Report>, rows: &[Row], r: &Report, depth: usize) -> bool {
    let Some(row) = rows.iter().find(|x| x.name == r.name) else { return false };
    let from_the_run = row.latest.is_some() && !row.made_after;
    if from_the_run || r.average_over.is_some() || matches!(r.kind, ReportKind::Statistic { .. }) {
        return from_the_run;
    }
    let needs: Vec<&Report> = fluidcraft::reports::needs(r).iter().filter_map(|n| reports.by_name(n)).collect();
    if needs.is_empty() {
        return row.latest.is_some() || row.pending == Some(FROM_SOLUTION);
    }
    // (a loop of reports has no values)
    depth < 8 && needs.iter().all(|o| given(reports, rows, o, depth + 1))
}

/// The cells of a run's mesh, from what it said when it started ([`RunManifest::summary`]).
pub(crate) fn cells_said(summary: &str) -> Option<f64> {
    // ("..., 2.35 M cells in all" after the coarsest grid's, for a refined lattice)
    let millions = || summary.rsplit(" M cells").nth(1)?.rsplit([' ', '\n']).next()?.parse::<f64>().ok().map(|m| 1e6 * m);
    crate::fv::cells_of(summary).map(|n| n as f64).or_else(millions)
}

/// The case has larger cells than Final would give it.
pub(crate) fn on_large_cells(case: &Case) -> bool {
    level_of(case).is_some_and(|l| l.finer().is_some())
}

/// Whether the parts of two cases, whose digests say `shapes`, are two designs: not the same one moved, turned or read in
/// another unit.
fn another_design(a: &Case, b: &Case, shapes: Shape) -> bool {
    let parts = |c: &Case| match c.tunnel.parts.is_empty() {
        true => vec![stl_part("", &c.tunnel.stl, c.tunnel.scale)],
        false => c.tunnel.parts.clone(),
    };
    let source = |p: &Part| {
        let mut s = p.source.clone();
        match &mut s {
            PartSource::Discrete { unit, .. } => *unit = Default::default(),
            PartSource::Buildings { wind_from, .. } => *wind_from = None,
            _ => {}
        }
        s
    };
    let (a, b) = (parts(a), parts(b));
    let alike = a.len() == b.len() && a.iter().zip(&b).all(|(p, q)| source(p) == source(q));
    let stand_alike = a.iter().zip(&b).all(|(p, q)| p.placement == q.placement && p.source == q.source);
    // (one that was changed in its file has the source and the place it had)
    shapes == Shape::Another && (!alike || stand_alike)
}

/// What the digests of two parts say of their shapes.
pub(crate) fn shape_of(a: Option<&str>, b: Option<&str>) -> Shape {
    match (a, b) {
        (Some(a), Some(b)) if a == b => Shape::Same,
        (Some(_), Some(_)) => Shape::Another,
        _ => Shape::Unknown,
    }
}

/// What the reports `names`, now with the values of `rows`, were in the run `then`.
pub fn were<'a>(rows: &[Row], then: &CaseRun, names: impl Iterator<Item = &'a str>) -> Vec<Was> {
    let of = |rows: &[Row], n: &str| rows.iter().find(|r| r.name == n).cloned();
    names.filter_map(|n| was(&of(rows, n)?, &of(&then.rows, n)?)).collect()
}

/// The value a run is judged by: the latest, or the mean of one that swings.
pub(crate) fn value(r: &Row) -> Option<f64> {
    let v = if r.trend == Some(Trend::Swings) { r.mean } else { r.latest };
    v.map(|v| r.read(v))
}

/// What the report of `now` was in an earlier run, `then`; none without a value in either, or in
/// another unit.
fn was(now: &Row, then: &Row) -> Option<Was> {
    let (new, old) = (value(now)?, value(then)?);
    if now.unit != then.unit {
        return None;
    }
    let unit = if then.unit.is_empty() { String::new() } else { format!(" {}", then.unit) };
    let swing = |r: &Row| if r.trend == Some(Trend::Swings) { 0.5 * (r.max.unwrap_or(0.0) - r.min.unwrap_or(0.0)) } else { 0.0 };
    // (a share of a temperature would depend on where its unit has its zero)
    let warm = matches!(then.unit.as_str(), "K" | "°C" | "°F");
    let same = if warm { 0.01 } else { 5e-4 * new.abs().max(old.abs()) };
    let change = match new - old {
        step if step.abs() <= same => Some("the same".to_string()),
        step if warm => Some(format!("{}{}", if step > 0.0 { "+" } else { "-" }, fluidcraft_advisor::degrees(step, &then.unit))),
        // a share of a value about zero, or of one that turned round, says nothing
        _ if old * new <= 0.0 || old.abs() <= swing(then).max(swing(now)) => None,
        _ => {
            let share = 100.0 * (new / old - 1.0);
            Some(match share.abs() {
                p if p < 9.95 => format!("{share:+.1} %"),
                p if p < 1000.0 => format!("{share:+.0} %"),
                _ => format!("{:.0} times as much", new / old),
            })
        }
    };
    Some(Was { report: now.name.clone(), value: format!("{}{unit}", number(old)), change })
}

/// The run that `run` of the case is compared with: the newest before it that ended with values. A
/// run of the case as it was stands beside another such run, where there is one, not beside a
/// variant of a study.
pub fn before(s: &Session, run: u32) -> Option<Arc<CaseRun>> {
    let runs = s.runs_of_case();
    let variant = runs.iter().find(|r| r.0 == run).is_some_and(|r| s.is_variant(&r.1));
    let newest = |of: &dyn Fn(&Path) -> bool| runs.iter().rev().filter(|r| r.0 < run && of(&r.1)).filter_map(|(n, d)| stored(s, *n, d).ok()).find(|r| r.counts());
    let own = if variant { None } else { newest(&|d| !s.is_variant(d)) };
    own.or_else(|| newest(&|_| true))
}

/// The run whose answer the case shows: the session's own, or in a case opened again that has not
/// run since, its newest stored one.
pub fn shown(s: &Session) -> Option<Arc<CaseRun>> {
    if s.reads_stored_run() {
        let (n, dir) = s.newest_run()?;
        return stored(s, n, &dir).ok();
    }
    own(s).map(Arc::new)
}

/// Run `run` of the case: the session's own, or a stored one.
pub fn find(s: &Session, run: u32) -> Option<Arc<CaseRun>> {
    let (n, dir) = s.runs_of_case().into_iter().find(|r| r.0 == run)?;
    own(s).filter(|o| o.folder == dir).map(Arc::new).or_else(|| stored(s, n, &dir).ok())
}

/// What was changed since `run` was made of the case, as it is now.
pub fn since(s: &Session, run: &CaseRun) -> Vec<Changed> {
    run.changed_in(&s.case, &s.files(), &[])
}

/// The newest run of the case with the set-up the case has now, which gave an answer: what Run
/// would find again.
pub fn as_now(s: &Session) -> Option<Arc<CaseRun>> {
    let files = s.files();
    let found_so = |r: &Arc<CaseRun>| {
        let answered = r.answered();
        r.counts() && r.of_this_version() && r.had(&s.case, &files, &answered.iter().map(String::as_str).collect::<Vec<_>>())
    };
    s.runs_of_case().iter().rev().filter_map(|(n, d)| stored(s, *n, d).ok()).find(found_so)
}

/// The session's run beside the one before it.
pub fn own_beside(s: &Session) -> Option<Beside> {
    let now = own(s)?;
    Some(now.beside(&*before(s, now.run)?))
}

/// `now` with the set-up of an earlier run of it, `then`: the part, the physics, the mesh, the solver
/// and how long it runs. What looks at the flow stays as it is now: scenes, plots, tables, views;
/// and so do the reports, with those of the run that are gone since, and the drag along its flow.
pub fn with_set_up_of(now: &Case, then: &Case) -> Case {
    /// The objects of `a`, and those of `b` that it lacks.
    fn both<T: Clone + fluidcraft::case::Named>(a: &ObjectList<T>, b: &ObjectList<T>) -> ObjectList<T> {
        a.iter().chain(b.iter().filter(|o| a.by_name(o.name()).is_none())).cloned().collect()
    }
    let mut c = then.clone();
    c.tunnel.out = now.tunnel.out.clone();
    c.reports = both(&now.as_run(then).reports, &then.reports);
    c.derived_parts = both(&now.derived_parts, &then.derived_parts);
    c.field_functions = both(&now.field_functions, &then.field_functions);
    // (its own values first: the set-up follows them)
    c.parameters = both(&then.parameters, &now.parameters);
    (c.monitors, c.scenes, c.tables, c.views) = (now.monitors.clone(), now.scenes.clone(), now.tables.clone(), now.views.clone());
    (c.study, c.accepted, c.units) = (now.study.clone(), now.accepted.clone(), now.units.clone());
    c
}

/// The runs of the case, newest first, each beside the one before it, or beside run `with`. Reading
/// them takes `time` at most, where that is given: the second value says how many are left then,
/// and the next call goes on with them.
pub fn table(s: &Session, with: Option<u32>, time: Option<Duration>) -> (Vec<Arc<Line>>, usize) {
    let began = Instant::now();
    let runs = s.runs_of_case();
    let own = own(s).map(Arc::new);
    let get = |i: usize| {
        let (n, dir) = &runs[i];
        own.as_ref().filter(|o| o.folder == *dir).cloned().or_else(|| Some(with_later(s, stored(s, *n, dir).ok()?)))
    };
    let with = with.and_then(|n| runs.iter().position(|r| r.0 == n)).and_then(get);
    let mut lines = vec![];
    for i in (0..runs.len()).rev() {
        if time.is_some_and(|t| !lines.is_empty() && began.elapsed() > t) {
            return (lines, i + 1);
        }
        let Some(run) = get(i) else { continue };
        let then = match &with {
            Some(w) => Some(w.clone()).filter(|w| w.run != run.run),
            // as [`before`] has it
            None => {
                let newest = |of: &dyn Fn(&Path) -> bool| (0..i).rev().filter(|j| of(&runs[*j].1)).filter_map(get).find(|t| t.counts());
                let own = if s.is_variant(&runs[i].1) { None } else { newest(&|d| !s.is_variant(d)) };
                own.or_else(|| newest(&|_| true))
            }
        };
        lines.push(line_of(s, &run, then.as_ref()));
    }
    (lines, 0)
}

// ---------------------------------------------------------------------------- reports that came after the runs

/// The reports that runs of the case have no value of as they are now, and that the flow those runs saved gives.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ReportsSince {
    /// Those that a run was not made with.
    pub added: Vec<String>,
    /// Those that are worked out in another way now: at another point, by another formula.
    pub changed: Vec<String>,
    /// The runs, newest first.
    pub runs: Vec<u32>,
}

/// Run `run` of the case and the reports that came after it, kept while neither changes.
fn later(s: &Session, run: &Arc<CaseRun>) -> Arc<Later> {
    let with = s.reports_now();
    let Ok(mut read) = s.runs_read.lock() else { return Arc::new(run.later(&s.case, None)) };
    let from_flow = read.from_flow.get(&run.its_flow()).cloned();
    let values = from_flow.as_ref().map(HashMap::len);
    let same = |l: &&KeptLater| Arc::ptr_eq(&l.run, run) && Arc::ptr_eq(&l.with, &with) && l.values == values;
    if let Some(l) = read.later.get(&run.folder).filter(same) {
        return l.is.clone();
    }
    let is = Arc::new(run.later(&s.case, from_flow.as_ref()));
    read.later.insert(run.folder.clone(), KeptLater { run: run.clone(), with, values, is: is.clone() });
    is
}

/// `run` as it stands in the table: with the case's reports as they are now, where its flow was read for them.
fn with_later(s: &Session, run: Arc<CaseRun>) -> Arc<CaseRun> {
    let asked = s.runs_read.lock().is_ok_and(|r| r.from_flow.contains_key(&run.its_flow()));
    asked.then(|| later(s, &run).run.clone()).flatten().unwrap_or(run)
}

/// The runs of the case that are stored, newest first, without the one that the session has in memory.
fn stored_runs(s: &Session) -> Vec<(u32, PathBuf)> {
    let own = s.run.as_ref().and(s.run_dir.as_deref()).map(crate::session::absolute);
    let mut runs = s.runs_of_case();
    runs.retain(|(_, d)| own.as_ref() != Some(&crate::session::absolute(d)));
    runs.reverse();
    runs
}

impl Session {
    /// The case's reports as they are now, the same for as long as they are.
    fn reports_now(&self) -> Arc<ReadWith> {
        let key = (self.case_no, self.revision());
        let Ok(mut read) = self.runs_read.lock() else { return Arc::new(ReadWith::of(&self.case)) };
        if let Some((_, now)) = read.reports.as_ref().filter(|(k, _)| *k == key) {
            return now.clone();
        }
        let now = ReadWith::of(&self.case);
        let now = read.reports.take().map(|(_, was)| was).filter(|was| **was == now).unwrap_or_else(|| Arc::new(now));
        read.reports = Some((key, now.clone()));
        now
    }

    /// The reports that came after runs of the case, and those that are worked out in another way since, where the flow that
    /// the runs saved gives their values: [`Reading`] has them in [`table`]. Looking at the runs takes `time` at most, where
    /// that is given: the second value says how many are left then, and the next call goes on with them.
    pub fn reports_since_runs(&self, time: Option<Duration>) -> (ReportsSince, usize) {
        let (began, runs, mut all) = (Instant::now(), stored_runs(self), ReportsSince::default());
        for (i, (n, dir)) in runs.iter().enumerate() {
            if time.is_some_and(|t| i > 0 && began.elapsed() > t) {
                return (all, runs.len() - i);
            }
            let Ok(run) = stored(self, *n, dir) else { continue };
            let l = later(self, &run);
            if !l.added.is_empty() || !l.changed.is_empty() {
                all.runs.push(run.run);
            }
            let new = |names: &[String], all: &[String]| names.iter().filter(|n| !all.contains(n)).cloned().collect::<Vec<_>>();
            all.added.extend(new(&l.added, &all.added));
            all.changed.extend(new(&l.changed, &all.changed));
        }
        // (one that a run was not made with, and another run had at another point)
        all.changed.retain(|n| !all.added.contains(n));
        (all, 0)
    }

    /// Read the flow of each run that has no value of one of `reports` for it, here and now. (All the reports the case has now
    /// come with them.)
    pub(crate) fn read_reports_since(&self, reports: &[String]) {
        for (n, dir) in stored_runs(self) {
            let Ok(run) = stored(self, n, &dir) else { continue };
            let l = later(self, &run);
            if l.added.iter().chain(&l.changed).any(|n| reports.contains(n)) {
                read_flow(&self.runs_read, &run, &self.case);
            }
        }
    }
}

/// Have the reports of `case` read from the flow that `run` saved, and keep what they gave.
fn read_flow(kept: &Mutex<Read>, run: &CaseRun, case: &Case) {
    let values = run.its_flow_gives(case);
    let Ok(mut read) = kept.lock() else { return };
    let all = read.from_flow.entry(run.its_flow()).or_default();
    all.extend(values);
    let all = all.clone();
    drop(read); // The file is flushed to the disk, which can take a while.
    run.keep(&all);
}

/// Reads the reports that came after the case's runs from the flow that each of them saved, one run after the other on a thread
/// of its own. [`table`] has them as they come. Dropped, it stops after the run it is at.
pub struct Reading {
    stop: Arc<AtomicBool>,
    done: Arc<AtomicUsize>,
    of: usize,
    thread: std::thread::JoinHandle<()>,
}

impl Drop for Reading {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
    }
}

impl Reading {
    /// Start with `runs`, those that [`Session::reports_since_runs`] names; none where there are none.
    pub fn start(s: &Session, runs: &[u32]) -> Option<Reading> {
        let runs: Vec<Arc<CaseRun>> = stored_runs(s).into_iter().filter(|r| runs.contains(&r.0)).filter_map(|(n, d)| stored(s, n, &d).ok()).collect();
        if runs.is_empty() {
            return None;
        }
        let (stop, done, of) = (Arc::new(AtomicBool::new(false)), Arc::new(AtomicUsize::new(0)), runs.len());
        let (kept, case) = (s.runs_read.clone(), s.case.clone());
        let go = {
            let (stop, done) = (stop.clone(), done.clone());
            move || {
                for run in runs.iter().take_while(|_| !stop.load(Ordering::SeqCst)) {
                    read_flow(&kept, run, &case);
                    done.fetch_add(1, Ordering::SeqCst);
                }
            }
        };
        let thread = std::thread::Builder::new().name("reports of earlier runs".into()).spawn(go).ok()?;
        Some(Reading { stop, done, of, thread })
    }

    /// Whether it has come to its end.
    pub fn is_finished(&self) -> bool {
        self.thread.is_finished()
    }

    /// How many runs were read, and of how many.
    pub fn progress(&self) -> (usize, usize) {
        (self.done.load(Ordering::SeqCst), self.of)
    }
}

/// [`CaseRun::line`], kept while neither run changes.
fn line_of(s: &Session, run: &Arc<CaseRun>, then: Option<&Arc<CaseRun>>) -> Arc<Line> {
    let key = (run.folder.clone(), then.map(|t| t.folder.clone()));
    let same = |k: &KeptLine| Arc::ptr_eq(&k.run, run) && k.then.as_ref().map(Arc::as_ptr) == then.map(Arc::as_ptr);
    if let Some(l) = s.runs_read.lock().ok().and_then(|r| r.lines.get(&key).filter(|k| same(k)).map(|k| k.line.clone())) {
        return l;
    }
    let line = Arc::new(run.line(then.map(|t| &**t)));
    if let Ok(mut read) = s.runs_read.lock() {
        read.lines.insert(key, KeptLine { run: run.clone(), then: then.cloned(), line: line.clone() });
    }
    line
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::ReportContext;
    use fluidcraft::tunnel::Sample;
    use fluidcraft_case::solver::EnergySpot;

    /// A run of a new case with `most` iterations that ended after `n` of them, with the force `fx` at each.
    fn ended(most: usize, n: usize, fx: impl Fn(usize) -> f64) -> CaseRun {
        let mut case = with_limit(&Case::starting(Default::default()), most);
        case.sync_setup();
        let samples: Vec<Sample> = (1..=n).map(|k| Sample { step: k, time: k as f64, force: [fx(k), 0.0, 0.0], ..crate::report_table::EMPTY }).collect();
        let rows = rows(&case.reports, &samples, Some(&ReportContext::new(2.0, 1.0, 10.0, 1.0)), "run 1", RunKind::Steady);
        let manifest = RunManifest { steps: n as u64, state: "finished".into(), ..RunManifest::new(1, "fv") };
        CaseRun { run: 1, folder: PathBuf::new(), manifest, case, rows }
    }

    fn with_limit(case: &Case, most: usize) -> Case {
        let mut c = case.clone();
        c.stopping.0.retain(|x| !matches!(x.kind, StopKind::Steps { .. }));
        c.stopping.0.push(StopCriterion { name: "Maximum steps".into(), enabled: true, logic: Default::default(), group: None, kind: StopKind::Steps { steps: most } });
        c
    }

    /// A file is known by what is in it: a copy of it in another folder is the same mesh, and so is one written again with the
    /// same in it. A run from before that was kept is not known to have read it.
    #[test]
    fn a_file_that_a_run_read_is_known_by_what_is_in_it() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-files-read-{}", std::process::id()));
        let read = |folder: &str, holds: &str| {
            let file = dir.join(folder).join("wing.msh");
            std::fs::create_dir_all(file.parent().unwrap()).unwrap();
            std::fs::write(&file, holds).unwrap();
            let mut s = Session::default();
            crate::execute(&mut s, "mesh.add", serde_json::json!({"mesh": {"name": "Wing", "type": "polyhedral", "source": "file", "path": file}})).unwrap();
            crate::execute(&mut s, "solver.set", serde_json::json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
            crate::execute(&mut s, "solver.use_mesh", serde_json::json!({"mesh": "Wing"})).unwrap();
            s.files()
        };
        let first = read("a", "a mesh");
        assert_eq!(first.others.keys().collect::<Vec<_>>(), ["Mesh \"wing.msh\""]);
        assert_eq!((read("b", "a mesh"), read("a", "a mesh")), (first.clone(), first.clone()));
        let other = read("a", "a finer mesh");
        assert!(other != first && first.had(&first) && !first.had(&other));
        assert!(!Files::default().had(&first), "nobody knows what it read");
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Two files with one name, in two folders, have one line. A change of either of them counts, and so does each in the
    /// other's place.
    #[test]
    fn of_two_files_with_one_name_both_count() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-files-of-one-name-{}", std::process::id()));
        let read = |low: &str, high: &str| {
            let mut case = Case::starting(Default::default());
            case.sync_setup();
            for (side, (folder, holds)) in case.setup.regions.0[0].boundaries.0.iter_mut().zip([("low", low), ("high", high)]) {
                let file = dir.join(folder).join("profile.csv");
                std::fs::create_dir_all(file.parent().unwrap()).unwrap();
                std::fs::write(&file, holds).unwrap();
                side.profile = Some(fluidcraft_case::profile::InletProfile { file, table: None, method: Default::default() });
            }
            other_files(&case)
        };
        let first = read("1", "22");
        assert_eq!(first.keys().collect::<Vec<_>>(), ["Profile \"profile.csv\""]);
        assert_eq!(read("1", "22"), first);
        for (low, high) in [("333", "22"), ("1", "4444"), ("22", "1"), ("1", "1")] {
            assert_ne!(read(low, high), first, "{low} and {high}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The same case can answer otherwise in another version of FluidCraft, so that is told as a change.
    #[test]
    fn another_version_is_a_change() {
        let by = |version: &str| {
            let mut r = ended(500, 300, |_| 10.0);
            r.manifest.fluidcraft_version = version.into();
            r
        };
        let says = |r: &CaseRun, then: &CaseRun| r.beside(then).line(3);
        assert_eq!(says(&by("0.14.0"), &by("0.14.0")), "Nothing was changed since run 1");
        assert_eq!(says(&by("0.14.0"), &by("0.13.0")), "Changed since run 1: FluidCraft 0.13.0 → 0.14.0");
        assert!(by(env!("CARGO_PKG_VERSION")).of_this_version() && !by("0.13.0").of_this_version());
    }

    /// However still its values stand, a run whose flow is wrong somewhere has no answer to use, and none
    /// that another run is compared with.
    #[test]
    fn a_wrong_flow_gives_no_answer_to_compare_with() {
        let sound = ended(500, 300, |_| 10.0);
        let mut wrong = sound.clone();
        wrong.manifest.finished_ms = Some(1);
        wrong.manifest.energy_spot = Some(EnergySpot { at: [1.0, 0.0, 0.25], speed: 471.0, times: 246.0, cells: 12, gained: None });
        assert!(sound.counts() && !wrong.counts());
        let a = wrong.answer().unwrap();
        assert_eq!((a.wrong, a.trend, a.line().as_str()), (true, None, "Drag coefficient 1.000, Drag force 10.00 N"));
        assert_eq!(a.in_words, "Do not use this answer: the flow is wrong in 12 cells, which hold up to 246 times more energy than what drives it.");
        assert!(wrong.beside(&sound).was.is_empty() && !sound.beside(&sound).was.is_empty());
        // while the run goes on nothing is said of the flow it had
        wrong.manifest.finished_ms = None;
        assert!(!wrong.answer().unwrap().wrong);
        // it stays in the run's folder, and folders from before it was kept can still be read
        let kept = serde_json::to_string(&wrong.manifest).unwrap();
        assert_eq!(serde_json::from_str::<RunManifest>(&kept).unwrap(), wrong.manifest);
        assert!(!serde_json::to_string(&sound.manifest).unwrap().contains("energy_spot"));
    }

    /// Cells larger than Final's can turn round which of two designs is better. One design that was moved, turned or
    /// read in another unit is one all the same.
    #[test]
    fn two_designs_on_large_cells_ask_for_final() {
        use fluidcraft::preflight::{set_level, Level};
        let of = |file: &str, level: Level, shape: &str| {
            let mut r = ended(500, 300, |_| 10.0);
            r.case.tunnel.stl = file.into();
            set_level(&mut r.case, level).unwrap();
            r.manifest.shape = Some(shape.into());
            r
        };
        let (draft, last) = (Level::Draft, Level::Final);
        let a = of("a.stl", draft, "a");
        assert_eq!(of("b.stl", draft, "b").beside(&a).to_pick_one, Some(PICK_ONE));
        assert_eq!(of("a.stl", Level::Standard, "b").beside(&a).to_pick_one, Some(PICK_ONE), "changed in its file");
        assert_eq!(of("b.stl", last, "b").beside(&a).to_pick_one, Some(PICK_ONE), "one of them was a Draft");
        assert_eq!(of("b.stl", last, "b").beside(&of("a.stl", last, "a")).to_pick_one, None);
        assert_eq!(of("b.stl", draft, "a").beside(&a).to_pick_one, None, "the same part under another name");
        // moved, turned or read in another unit
        let mut turned = of("a.stl", draft, "turned");
        turned.case.tunnel.parts = vec![stl_part("Part", &turned.case.tunnel.stl, turned.case.tunnel.scale)];
        turned.case.tunnel.parts[0].placement.rotate[2] = 5.0;
        let mut larger = of("a.stl", draft, "larger");
        larger.case.tunnel.scale *= 1000.0;
        for r in [&turned, &larger] {
            assert!(!r.beside(&a).changed.is_empty() && r.beside(&a).to_pick_one.is_none(), "{:?}", r.beside(&a));
        }
        // there is nothing to pick by before the run is done, or in a flow that is wrong
        let (mut going, mut wrong) = (of("b.stl", draft, "b"), of("b.stl", draft, "b"));
        going.manifest.state = "running".into();
        wrong.manifest.energy_spot = Some(EnergySpot { at: [0.0; 3], speed: 471.0, times: 246.0, cells: 12, gained: None });
        assert_eq!((going.beside(&a).to_pick_one, wrong.beside(&a).to_pick_one), (None, None));
    }

    /// Another limit on its length makes another run only where the run would have ended elsewhere.
    #[test]
    fn a_longer_limit_asks_for_a_new_run_only_where_it_changes_the_answer() {
        let (steady, drifts) = (|_: usize| 10.0, |k: usize| 10.0 + 0.01 * k as f64);
        let had = |r: &CaseRun, most: usize| r.had(&with_limit(&r.case, most), &Files::default(), &[]);
        // ended by itself, before the limit
        let r = ended(500, 300, drifts);
        assert!(had(&r, 500) && had(&r, 1000) && had(&r, 301), "it would have ended there all the same");
        assert!(!had(&r, 300) && !had(&r, 200), "with a limit that it came to");
        // ended by the limit: a new one when it was still on its way, or nobody can tell
        assert!(had(&ended(300, 300, steady), 600));
        assert!(!had(&ended(300, 300, drifts), 600));
        assert!(!had(&ended(20, 20, steady), 600));
        assert!(!had(&ended(300, 300, steady), 200));
        // more iterations were asked of one that its limit had ended: it has settled, or is still on its way
        let (settled, moves) = (ended(200, 300, steady), ended(200, 300, drifts));
        assert!(had(&settled, 200) && had(&settled, 600) && had(&moves, 200) && !had(&moves, 600));
        // another criterion is another run
        let mut other = with_limit(&r.case, 1000);
        other.stopping.0.push(StopCriterion::new(StopKind::Residual { equations: vec![], below: 1e-9 }));
        assert!(!r.had(&other, &Files::default(), &[]));
    }
}
