//! The state one user (or one agent) works on: the case being set up, the part and the run.

use crate::journal::{History, Snapshot};
use crate::run::{Budget, EventTap, RunEvent, RunHandle, RunRequest, RunSpec};
use fluidcraft::case::{Case, Edit, Touched};
use fluidcraft::geometry::TriMesh;
use fluidcraft_case::regime::Passage;
use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// The imported part, as read from its STL file.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    pub path: PathBuf,
    pub triangles: usize,
    /// Bounding-box size in file units.
    pub size: [f64; 3],
}

/// `p` as an absolute path (taken from the working folder when it is relative), for messages
/// that say which file or folder was tried; `p` itself when the working folder is unknown.
pub(crate) fn absolute(p: &Path) -> PathBuf {
    std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf())
}

/// The run facts of the run shown ([`crate::runs::ShownKey`]), and of one that goes.
pub(crate) type RunFactsCache = (crate::runs::ShownKey, Option<fluidcraft_advisor::RunFacts>);

pub struct Session {
    pub case: Case,
    pub case_path: Option<PathBuf>,
    pub part: Option<Part>,
    pub run: Option<RunHandle>,
    /// A parameter study running in the background on copies of the case.
    pub study: Option<crate::study::StudyHandle>,
    /// A wind comfort study that runs in the background on turned copies of the case, or has run.
    pub wind_comfort: Option<crate::wind_comfort::StudyHandle>,
    pub(crate) notify: Arc<dyn Fn() + Send + Sync>,
    /// Gets every event of the runs this session starts, with the run's number (Studio's
    /// live view); runs then also send a velocity picture about once a second.
    pub tap: Option<Arc<dyn Fn(u64, RunEvent) + Send + Sync>>,
    /// Number of the latest run (1 for the first).
    pub run_id: u64,
    /// Journal and undo/redo.
    pub history: History,
    /// The case as it was last saved or opened (what "unsaved changes" compares with).
    pub saved: Case,
    /// Writes unsaved work to a recovery file (None: off, the default for library use).
    pub autosave: Option<crate::recovery::Autosave>,
    /// Named versions of the case, kept next to the case file.
    pub versions: Vec<crate::recovery::Version>,
    /// Write each run's results to `<output>/runs/<NNN>/` (on by default).
    pub record_results: bool,
    /// Where a case that has no file yet writes its results: `<this>/Untitled/<out>`. None (the
    /// default, as for the MCP server and library use): the working folder. Studio sets it.
    pub unsaved_output_root: Option<PathBuf>,
    /// Save the fields every this many seconds of physical time during a run, overriding the
    /// case's saved-states setting (run.start's history_every_s; None: the case's setting).
    pub history_every: Option<f64>,
    /// The result folder of the latest run.
    pub run_dir: Option<PathBuf>,
    /// A saved state opened for looking at (results.open): scenes, probes and exports read it
    /// instead of the run's fields until it is closed or a run starts.
    pub opened: Option<OpenedState>,
    /// What the user should know and no command's answer says (a recovery file that could not be
    /// written). Studio takes them and shows them in its output window.
    pub notices: Vec<String>,
    /// The case as it was when the latest run started: the advisor checks that run only while
    /// the setup is unchanged.
    pub case_at_run: Option<Case>,
    /// The case's parts, where they stood, that [`Session::part`] was made from.
    part_made_from: Vec<fluidcraft::parts::Part>,
    /// The advisor's facts of the latest run (they are read every frame in Studio).
    pub(crate) run_facts_cache: std::sync::Mutex<Option<RunFactsCache>>,
    /// Which of the cases this session has had it is at: a new case, and one opened, gets the next
    /// number, and undo goes back to the one before it.
    pub(crate) case_no: u64,
    /// The cases it has had so far.
    cases: u64,
    /// The folders of the runs made here, each with the case it is of ([`Session::runs_of_case`]).
    pub(crate) made_runs: Vec<(u64, PathBuf)>,
    /// The latest run's number, when the case was saved in another folder since it was made and
    /// that folder calls it something else than its own name.
    pub(crate) run_no: Option<u32>,
    /// The case file the runs are of, when the session has a copy of the case (a queued job).
    pub runs_of: Option<PathBuf>,
    /// What a parameter study changed in this copy of the case ([`fluidcraft_case::results::RunManifest::variant`]).
    pub(crate) variant: Option<String>,
    /// The case that has no study kept with it, when that was looked for ([`Session::find_study`]).
    pub(crate) no_study: Option<u64>,
    pub(crate) runs_read: std::sync::Arc<std::sync::Mutex<crate::runs::Read>>,
}

impl Default for Session {
    fn default() -> Self {
        Session::new(Arc::new(|| {}))
    }
}

impl Session {
    /// `notify` is called from the solver thread whenever the run has news (Studio passes a
    /// repaint request).
    pub fn new(notify: Arc<dyn Fn() + Send + Sync>) -> Session {
        let mut s = Session {
            case: Case::default(),
            case_path: None,
            part: None,
            run: None,
            study: None,
            wind_comfort: None,
            notify,
            tap: None,
            run_id: 0,
            history: History::default(),
            saved: Case::default(),
            autosave: None,
            versions: vec![],
            record_results: true,
            unsaved_output_root: None,
            history_every: None,
            run_dir: None,
            opened: None,
            notices: vec![],
            case_at_run: None,
            part_made_from: vec![],
            run_facts_cache: Default::default(),
            case_no: 0,
            cases: 0,
            made_runs: vec![],
            run_no: None,
            runs_of: None,
            variant: None,
            no_study: None,
            runs_read: Default::default(),
        };
        // start with the automatic values filled in, so undoing every command returns to this
        // state and a fresh session has no unsaved changes
        s.refresh_auto();
        s.saved = s.case.clone();
        s
    }

    pub fn running(&self) -> bool {
        self.run.as_ref().is_some_and(|r| r.progress(|p| p.state.active()))
    }

    /// The case is another one from here on: a new one, or one opened. A run that has ended goes with the
    /// case it is of, so this one shows the runs of its own ([`Session::reads_stored_run`]).
    pub(crate) fn another_case(&mut self) {
        self.new_study(None);
        // (a study of the wind comfort goes on, so that the flow of one direction can be looked at
        // while the others run; what one that is over found is in files beside its case)
        self.wind_comfort = self.wind_comfort.take().filter(|h| h.running());
        self.cases += 1;
        self.case_no = self.cases;
        if !self.running() {
            (self.run, self.run_dir, self.run_no, self.opened) = (None, None, None, None);
        }
    }

    /// Read an STL part. Returns a note when the units were guessed.
    pub fn import_stl(&mut self, p: &Path, unit_given: bool) -> Result<Option<String>, String> {
        self.import_stl_checked(p, unit_given, false).map(|(note, _)| note)
    }

    /// [`Self::import_stl`], and with `check` how closed the surface is (open and non-manifold
    /// edges, counted on the same triangles that were read).
    pub fn import_stl_checked(&mut self, p: &Path, unit_given: bool, check: bool) -> Result<(Option<String>, Option<fluidcraft::surfaceops::Closure>), String> {
        let tris = fluidcraft::stl::read_stl(p).map_err(|e| format!("{}: {e}", absolute(p).display()))?;
        if tris.is_empty() {
            return Err(format!("{}: no triangles", absolute(p).display()));
        }
        let n = tris.len();
        let closure = check.then(|| fluidcraft::surfaceops::closure(&tris));
        let (lo, hi) = TriMesh::new(tris).aabb();
        let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
        self.part = Some(Part { path: p.to_path_buf(), triangles: n, size });
        self.case.tunnel.stl = p.to_path_buf();
        // CAD exports are usually in millimetres: a part larger than 20 "metres" almost
        // certainly is one (the same rule as Studio)
        if !unit_given && self.case.tunnel.scale == 1.0 && size.iter().cloned().fold(0.0, f64::max) > 20.0 {
            self.case.tunnel.scale = 1e-3;
            return Ok((Some("the part looks like it is in millimetres; unit set to mm".into()), closure));
        }
        Ok((None, closure))
    }

    pub fn open_case(&mut self, p: &Path) -> Result<Vec<String>, String> {
        let c = Case::load(p).map_err(|e| format!("{}: {e}", absolute(p).display()))?;
        let mut notes = self.adopt_case(c, Some(p.to_path_buf()));
        self.another_case();
        match crate::recovery::load_versions(p) {
            Ok(v) => self.versions = v,
            Err(e) => {
                self.versions.clear();
                notes.push(format!("the case's named versions could not be read: {e}"));
            }
        }
        // the automatic values (precision, collision, turbulence) a file may leave out are filled
        // in now, so a case just opened has no unsaved changes
        self.refresh_auto();
        self.mark_saved();
        Ok(notes)
    }

    /// Make `c` the case (belonging to the file `path`) and read the part it refers to.
    pub fn adopt_case(&mut self, c: Case, path: Option<PathBuf>) -> Vec<String> {
        let mut notes = vec![];
        self.case = c;
        self.case_path = path;
        // the geometry, then the setup as the parts and settings are now: a part's file may have
        // changed since the case was saved, and a part that could not be made may be made now.
        // Making the parts tells the setup their surfaces, so they are made once.
        fluidcraft::parts::forget_failed_surface_names();
        let made = self.remake_part();
        self.case.sync_setup_parts();
        if let Err(e) = made {
            notes.push(if self.case.tunnel.parts.is_empty() { format!("the case's part could not be read: {e}") } else { format!("the case's parts could not be made: {e}") });
        }
        // a case from before the run's rules were all criteria: show them
        notes.extend(self.case.show_hidden_criteria());
        notes
    }

    /// Make the case's geometry again, for the part's size and triangle count: from its parts
    /// when it has any (a parametric part is rebuilt by SolidCraft), else from its STL file.
    /// On an error the case has no part.
    pub fn remake_part(&mut self) -> Result<(), String> {
        self.part = None;
        if self.case.tunnel.parts.is_empty() {
            if self.case.tunnel.stl.as_os_str().is_empty() {
                return Ok(());
            }
            let stl = self.case.tunnel.stl.clone();
            return self.import_stl(&stl, true).map(|_| ());
        }
        let placed = self.case.in_lab();
        let tris = fluidcraft::tunnel::read_part(&placed.tunnel_opts())?;
        self.part_made_from = placed.tunnel.parts.clone();
        let n = tris.len();
        let (lo, hi) = TriMesh::new(tris).aabb();
        self.part = Some(Part { path: self.case_path.clone().unwrap_or_default(), triangles: n, size: [0, 1, 2].map(|a| hi[a] - lo[a]) });
        Ok(())
    }

    /// Switch autosave on, writing recovery files to `dir` (see [`crate::recovery`]).
    pub fn enable_autosave(&mut self, dir: PathBuf) {
        self.autosave = Some(crate::recovery::Autosave::new(dir));
    }

    /// True when the case differs from the file it was opened from or last saved to.
    pub fn dirty(&self) -> bool {
        let mut c = self.case.clone();
        c.sync_setup();
        c != self.saved
    }

    /// The case is saved (or freshly opened): nothing is unsaved, the recovery file goes.
    pub fn mark_saved(&mut self) {
        let mut c = self.case.clone();
        c.sync_setup();
        self.saved = c;
        if let Some(a) = self.autosave.as_mut() {
            a.clear();
        }
    }

    /// Write unsaved work to the recovery file, or remove the file when nothing is unsaved.
    /// `last_change` names what changed (a command id).
    pub fn autosave(&mut self, last_change: &str) {
        if self.autosave.is_none() {
            return;
        }
        let dirty = self.dirty();
        let runs = self.all_made().iter().filter(|r| r.0 == self.case_no).map(|r| absolute(&r.1)).collect();
        let a = self.autosave.as_mut().unwrap();
        if dirty {
            let r = a.write(&self.case, self.case_path.as_deref(), runs, last_change);
            self.notices.extend(a.told(r));
        } else {
            a.clear();
        }
    }

    /// For front ends that change the case directly (GUI fields): call often; writes the
    /// recovery file at most every two seconds.
    pub fn tick_autosave(&mut self) {
        if self.autosave.as_ref().is_some_and(|a| a.since_last_ms() >= 2000) {
            self.autosave("edit");
        }
    }

    /// Apply a change to the case's objects. A running case gets new stopping criteria and
    /// reports at once; other changes apply to the next run.
    pub fn apply(&mut self, e: Edit) -> Result<Touched, String> {
        // only advice that is firing, at the node it fires at, can be accepted
        if let Edit::AcceptAdvice { rule, node, .. } = &e {
            self.check_accept(rule, node)?;
        }
        let t = self.case.apply(e)?;
        self.push_criteria();
        Ok(t)
    }

    /// The case, its file and its part as they are now, for an undo point.
    pub fn snapshot(&self, label: &str) -> Snapshot {
        Snapshot {
            label: label.to_string(),
            case: self.case.clone(),
            case_path: self.case_path.clone(),
            case_no: self.case_no,
            part: self.part.clone(),
            at_ms: 0,
            by: String::new(),
        }
    }

    /// Put back a snapshot. A running case gets the restored stopping criteria and reports.
    pub fn restore(&mut self, s: Snapshot) {
        self.case = s.case;
        (self.case_path, self.case_no) = (s.case_path, s.case_no);
        self.part = s.part;
        self.push_criteria();
    }

    /// Make an undo point for a change about to be made outside the commands (a GUI field).
    pub fn mark_undo(&mut self, label: &str) {
        let s = self.snapshot(label);
        self.history.push_undo(s);
    }

    /// Send the case's stopping criteria and reports to a running case, how its residual plot
    /// scales the residuals (which its Residual limit reads), and its numerics. A finite-volume run
    /// that has ended gives the reports made or changed since their values from its solution
    /// ([`Session::await_reports`] waits for them).
    pub fn push_criteria(&self) {
        if let Some(r) = self.run.as_ref() {
            let active = r.progress(|p| p.state.active());
            if active || r.can_go_on() {
                r.request(RunRequest::ReportsOn(Box::new(crate::run::ReportsOn::of(&self.case))));
                // expression reports with the parameters' values
                r.request(RunRequest::Criteria(self.case.stopping.clone(), self.case_of_run().reports_with_parameters()));
            }
            if active {
                r.request(RunRequest::Scenes(self.case.scenes.clone()));
                r.request(RunRequest::Normalisation(self.case.residual_normalisation()));
            }
        }
        self.push_numerics();
    }

    /// Before a command reads the values of the case's reports: wait until a run that has ended
    /// has given those made or changed since theirs.
    pub fn await_reports(&self) {
        if let Some(r) = self.run.as_ref() {
            r.await_reports();
        }
    }

    /// Send the case's finite-volume numerics to its run, as STAR-CCM+ takes a changed
    /// under-relaxation factor while it iterates: a running case takes them from its next
    /// iteration (a run in time: its next time step), a run that waits with its solution when
    /// it goes on. Says when, `None` without such a run (or numerics this solver keeps).
    pub fn push_numerics(&self) -> Option<String> {
        if self.case.numerics_refused().is_some() {
            return None;
        }
        let r = self.run.as_ref()?;
        let next = if self.case.solver.method.run_kind() == fluidcraft::case::RunKind::Transient { "time step" } else { "iteration" };
        if r.progress(|p| p.state.active()) {
            r.request(RunRequest::Numerics(self.case.solver.numerics.clone()));
            Some(format!("run {} takes it from its next {next}", self.run_number()))
        } else if self.live_solution() && self.solution_outdated().is_none() {
            Some(format!("run {} takes it from its first {next} when Run or Step goes on", self.run_number()))
        } else {
            None
        }
    }

    /// Make the part again when a frame that one of the parts is placed in has moved.
    fn follow_the_frames(&mut self) {
        let framed = self.case.tunnel.parts.iter().any(|p| p.placement.frame.is_some());
        if framed && self.part.is_some() && *self.case.parts_in_lab() != self.part_made_from[..] {
            // (parts that cannot be made now say so where the part is asked for)
            let _ = self.remake_part();
        }
    }

    /// Bring automatic values in step with the case: the collision model (from the part's
    /// Reynolds number), the finite-volume turbulence model (from the flow regime around the parts,
    /// where nothing blows from how fast the fluid rises along them by their warmth, or in the passages
    /// inside them) and the precision (from the solver). Commands call it before
    /// and after they run.
    pub fn refresh_auto(&mut self) {
        self.follow_the_frames();
        let size = self.part.as_ref().map(|p| p.size.map(|v| v * self.case.tunnel.scale));
        fluidcraft::preflight::refresh_collision(&mut self.case, size);
        match self.case.inside() {
            None => match crate::warmth::in_still_fluid(&self.case) {
                Some(rising) => fluidcraft::preflight::refresh_rising_turbulence(&mut self.case, rising.rayleigh),
                None => fluidcraft::preflight::refresh_turbulence(&mut self.case, size),
            },
            Some(Ok(_)) => {
                let nu = self.case.tunnel.nu;
                let passage = crate::inside::passages_of(&self.case).and_then(|p| p.fastest).map(|(speed, diameter)| Passage { speed, nu, diameter });
                fluidcraft::preflight::refresh_passage_turbulence(&mut self.case, passage);
            }
            // the parts say nothing now: the model stays
            Some(Err(_)) => {}
        }
        fluidcraft::preflight::refresh_precision(&mut self.case);
        // potential flow or uniform: the automatic start follows steady or transient
        self.case.setup.refresh_starts();
        self.adopt_run_values();
    }

    /// Keep the time step the latest run picked for itself ([`crate::run::RunEvent::TimeStep`])
    /// as the physics' automatic time step, unless you set one: in the case and in what the run
    /// was made from, so `value.explain` tells it and the run stays the current one. Only while
    /// the setup is the one the run was made from.
    pub fn adopt_run_values(&mut self) {
        let Some(dt) = self.run.as_ref().and_then(|r| r.progress(|p| p.time_step.clone())) else {
            return;
        };
        if self.case_at_run.as_ref().is_none_or(|c| c.setup != self.case.setup) {
            return;
        }
        for case in std::iter::once(&mut self.case).chain(self.case_at_run.as_mut()) {
            let Some(k) = case.setup.regions.get(0).and_then(|r| case.setup.physics.find(&r.physics)) else {
                continue;
            };
            if let Some(p) = case.setup.physics.get_mut(k).filter(|p| !p.time_step.locked && p.time_step != dt) {
                p.time_step = dt.clone();
            }
        }
    }

    /// What a run of the case as set up now will cost: grid, memory, device, time. `None`
    /// without a part or when the solver is not the lattice Boltzmann one.
    pub fn estimate(&self) -> Option<fluidcraft::preflight::Estimate> {
        let part = self.part.as_ref()?;
        if !matches!(self.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. }) {
            return None;
        }
        let o = self.case.in_lab().tunnel_opts();
        Some(fluidcraft::preflight::estimate(&o, &self.case.stopping, part.size.map(|v| v * o.scale), self.case.gpu()))
    }

    /// What a finite-volume run of the case as set up now will cost ([`crate::cost`]): cells,
    /// memory, device, time. `status` is where the solver's mesh stands ([`crate::mesh::status`]);
    /// without one it is worked out here. `None` for the lattice solver, and while the cells of
    /// the mesh are not known.
    pub fn fv_estimate(&self, status: Option<&crate::mesh::MeshStatus>) -> Option<crate::cost::FvEstimate> {
        let e = self.fv_estimate_alone(status)?;
        let like = self.settled_like(&self.case, e.cells);
        Some(e.with_like(like))
    }

    /// [`Session::fv_estimate`] without what the case's runs tell of the time.
    pub(crate) fn fv_estimate_alone(&self, status: Option<&crate::mesh::MeshStatus>) -> Option<crate::cost::FvEstimate> {
        self.with_solver_mesh(status, |st| crate::cost::estimate(&self.case, st, self.part_size()))
    }

    /// [`Session::fv_estimate`] at each fidelity; empty for a case that has none to pick.
    pub fn fv_levels(&self, status: Option<&crate::mesh::MeshStatus>) -> Vec<(fluidcraft::preflight::Level, crate::cost::FvEstimate)> {
        let all = self.with_solver_mesh(status, |st| Some(crate::cost::levels(&self.case, st, self.part_size()))).unwrap_or_default();
        let like = |l, cells| {
            let mut case = self.case.clone();
            fluidcraft::preflight::set_level(&mut case, l).ok()?;
            self.settled_like(&case, cells)
        };
        all.into_iter().map(|(l, e)| (l, like(l, e.cells), e)).map(|(l, like, e)| (l, e.with_like(like))).collect()
    }

    /// The part's size as the case scales it, m.
    pub(crate) fn part_size(&self) -> Option<[f64; 3]> {
        self.part.as_ref().map(|p| p.size.map(|v| v * self.case.tunnel.scale))
    }

    /// `f` of where the finite-volume solver's mesh stands.
    fn with_solver_mesh<T>(&self, status: Option<&crate::mesh::MeshStatus>, f: impl Fn(&crate::mesh::MeshStatus) -> Option<T>) -> Option<T> {
        if !self.case.solver.method.is_fv() {
            return None;
        }
        match status {
            Some(st) => f(st),
            None => f(&crate::mesh::status(&self.case, self.case_path.as_deref(), self.part_box(), &self.case.solver.mesh).ok()?),
        }
    }

    /// What a run of the case still needs before it can start, in words; `None` when nothing is
    /// missing. A mesh read from a file holds the geometry, so a finite-volume run on one needs
    /// no part; every other mesh is made around the part.
    /// Whether the case runs on a refined lattice (several grid levels): such a run saves no
    /// restart files yet, and a restart file of an earlier run is for another grid.
    pub fn refined_lattice(&self) -> bool {
        if self.case.solver.method.is_fv() {
            return false;
        }
        let o = self.case.tunnel_opts();
        o.refinement.levels_for(o.cells) > 0
    }

    pub fn missing_for_run(&self) -> Option<String> {
        use fluidcraft::case::{MeshKind, PolySource};
        let kind = self.case.active_mesh().map(|m| &m.kind);
        let from_file = matches!(kind, Some(MeshKind::Polyhedral { source: PolySource::File { .. } }));
        if self.part.is_some() || (from_file && self.case.solver.method.is_fv()) {
            return None;
        }
        // a case whose part or parts could not be made: the cause, not that a part is missing
        if let Some(why) = self.part_problem() {
            return Some(why);
        }
        if !self.case.tunnel.parts.is_empty() {
            return Some("the case's parts have not been made: open the case again (case.open) or start the run (run.start) to make them".into());
        }
        let first = "no part: import a part first (geometry.import or parts.add)";
        Some(match kind {
            None => format!("the solver has no mesh \"{}\": pick one (solver.use_mesh)", self.case.solver.mesh),
            Some(MeshKind::Lattice { .. }) => format!("{first}; the lattice is laid out around it"),
            Some(MeshKind::Polyhedral { source: PolySource::Block { .. } }) => format!("{first}; the block mesh is sized from it"),
            Some(MeshKind::Polyhedral { source: PolySource::Automated { .. } }) => {
                format!("{first}; the automated mesh is made around it. A mesh made elsewhere runs without a part: import it as a mesh and use it for the solver")
            }
            // a mesh file with the lattice solver: the case check says that this does not fit
            Some(MeshKind::Polyhedral { source: PolySource::File { .. } }) => format!("{first}; the lattice solver lays its lattice out around it"),
        })
    }

    /// Why the case has no part, as far as is known without making anything (this is asked every
    /// frame of a window): its parts' first failure (what the case made when it was opened or
    /// last checked), or the file of its one STL part that is not there. `None` when nothing is
    /// known to be wrong with them.
    pub fn part_problem(&self) -> Option<String> {
        let t = &self.case.tunnel;
        if t.parts.is_empty() {
            return (!t.stl.as_os_str().is_empty() && !t.stl.is_file()).then(|| format!("the case's part could not be read: {} is not there; import it again (geometry.import)", absolute(&t.stl).display()));
        }
        let base = Path::new(".");
        t.parts.iter().find_map(|p| p.problem(base)).map(|e| format!("the case's parts could not be made: {e}"))
    }

    pub fn start_run(&mut self) -> Result<(), String> {
        self.start_run_from(None)
    }

    /// Start a run; with `resume`, continue from that restart file (of an earlier run of this
    /// case) instead of starting afresh. The continuation is a new run in the output folder.
    pub fn start_run_from(&mut self, resume: Option<PathBuf>) -> Result<(), String> {
        self.start_run_with(resume, Budget::Criteria)
    }

    /// [`Session::start_run_from`], going as far as `budget` says before the run waits
    /// (Step on a case without a solution runs a few steps).
    pub fn start_run_with(&mut self, resume: Option<PathBuf>, budget: Budget) -> Result<(), String> {
        // the setup as the parts are made now, so the checks see the surfaces the run meshes
        fluidcraft::parts::forget_failed_surface_names();
        self.case.sync_setup_parts();
        // parts that could not be made when the case was opened may be made now (SolidCraft
        // installed since): the case has its part again
        if self.part.is_none() && !self.case.tunnel.parts.is_empty() {
            let _ = self.remake_part();
        }
        self.refresh_auto();
        if self.running() {
            return Err("a run is already going; stop it first (run.stop)".into());
        }
        let earlier = resume.as_deref().and_then(|file| self.earlier(file)).map(Arc::new);
        // the new run's fields are what scenes show from now on
        self.opened = None;
        if self.study.as_ref().is_some_and(|s| s.running()) {
            return Err("a parameter study is running; wait for it or stop it (study.stop)".into());
        }
        if self.wind_comfort.as_ref().is_some_and(|s| s.running()) {
            return Err("a wind comfort study is running; wait for it or stop it (wind_comfort.stop)".into());
        }
        let fv = self.case.solver.method.is_fv();
        let from_file = mesh_from_file(&self.case);
        if let Some(m) = self.missing_for_run() {
            return Err(m);
        }
        if let Some(i) = self.case.check().into_iter().find(|i| i.error) {
            return Err(i.message);
        }
        // directions and placements written in a frame, as lab ones: what the run is made from
        let mut run_case = self.case.clone();
        run_case.resolve_frames();
        let record = if self.record_results { Some(self.result_writer()?) } else { None };
        (self.run_dir, self.run_no) = (record.as_ref().map(|r| r.dir.clone()), None);
        self.made_runs.extend(self.run_dir.iter().map(|d| (self.case_no, d.clone())));
        // a lattice run's scenes draw their pictures (Save a picture every) from the case as run
        let pictures_case = (!fv).then(|| Arc::new(self.case.clone()));
        let record = record.map(|w| crate::run::Record::new(w, self.save_fields()).with_autosave(self.case.solver.autosave()).with_case(pictures_case));
        let fv = if fv {
            // the run's copy of the case names the files of its generated meshes
            let mut case = run_case.clone();
            crate::mesh::for_run_copy(&mut case, self.case_path.as_deref(), None);
            Some(crate::fv::FvJob { case, part_box: if from_file { None } else { self.part_box() } })
        } else {
            None
        };
        let spec = RunSpec {
            opts: run_case.tunnel_opts(),
            gpu: fluidcraft::preflight::try_card(self.case.gpu()),
            stopping: self.case.stopping.clone(),
            reports: self.case.reports_with_parameters(),
            live_slices: self.tap.is_some() && fv.is_none(),
            scenes: self.case.scenes.clone(),
            live_fields: self.tap.is_some(),
            record,
            fv,
            resume,
            earlier,
            surface_part: self.case.plain_part(),
            budget,
            normalisation: self.case.residual_normalisation(),
        };
        self.run = None;
        self.case_at_run = Some(self.case.clone());
        self.run_id += 1;
        let id = self.run_id;
        let tap: Option<EventTap> = self.tap.clone().map(|t| Arc::new(move |e| t(id, e)) as EventTap);
        self.run = Some(RunHandle::start(spec, self.notify.clone(), tap));
        Ok(())
    }
}

impl Session {
    /// The case as the latest run is read, which its reports are worked out from ([`Case::as_run`]).
    pub fn case_of_run(&self) -> Cow<'_, Case> {
        self.case_at_run.as_ref().filter(|_| self.run.is_some()).map_or(Cow::Borrowed(&self.case), |then| self.case.as_run(then))
    }

    /// What the latest run is called: its number in the output folder, as the folder, the list of
    /// saved runs and the Report values table have it, else its number in this session.
    pub fn run_number(&self) -> u64 {
        let folder = || self.run_dir.as_ref()?.file_name()?.to_str()?.parse().ok();
        self.run_no.map(u64::from).or_else(folder).unwrap_or(self.run_id)
    }

    /// Another number once a command, or a change of the preferred units, may have made what was
    /// worked out from the case out of date: what is kept between frames is kept until then.
    pub fn revision(&self) -> u64 {
        self.history.last_seq() + fluidcraft_case::units::changes()
    }

    /// The latest run has ended with its solution still in memory, so Run and Step can go on
    /// with it ([`Session::continue_run`]).
    pub fn live_solution(&self) -> bool {
        self.run.as_ref().is_some_and(|r| r.can_go_on())
    }

    /// What changed since the latest run started that its solution was made from: the setup
    /// (physics, regions, boundaries, materials), the solver, the mesh or the wind tunnel's part
    /// and flow, in words. `None` when nothing did; stopping criteria, reports, plots, scenes,
    /// derived parts and the numerics may change and the run goes on with them.
    pub fn solution_outdated(&self) -> Option<String> {
        let then = self.case_at_run.as_ref()?;
        let now = &self.case;
        // the tunnel's run length and output folder are not what the solution is made of
        let tunnel = |c: &Case| fluidcraft::tunnel::TunnelOpts { flow_throughs: 0.0, out: PathBuf::new(), ..c.tunnel.clone() };
        let mesh = |c: &Case| c.active_mesh().map(|m| m.kind.clone());
        let mut what = vec![];
        if then.setup != now.setup {
            what.push("the setup (physics, regions, boundaries or materials)");
        }
        if then.solver.method != now.solver.method {
            what.push("the solver");
        }
        if mesh(then) != mesh(now) {
            what.push("the mesh");
        }
        if tunnel(then) != tunnel(now) {
            what.push("the part or the flow");
        }
        (!what.is_empty()).then(|| format!("{} changed since run {} started", join_and(&what), self.run_number()))
    }

    /// Go on with the latest run's solution, as far as `budget` says: Run (until the stopping
    /// criteria say so; Maximum steps counts the steps the run has done already) or Step (a few
    /// steps whatever the criteria say). The run counts on from its last step and writes into
    /// the same result folder. Refused while a run goes, without a solution in memory, when the
    /// case changed since the run started in what its solution is made of, and when a stopping
    /// criterion is met already. Returns the run's step limit now.
    pub fn continue_run(&mut self, budget: Budget) -> Result<Option<usize>, String> {
        if self.running() {
            return Err("a run is already going".into());
        }
        if !self.live_solution() {
            return Err("there is no solution to go on with: start a run (run.start)".into());
        }
        if let Some(why) = self.solution_outdated() {
            return Err(format!("{why}, so its solution does not fit the case any more: start over (run.clear, then run.start)"));
        }
        // the run's fields are what scenes show from now on
        self.opened = None;
        // what its reports are taken on may have been changed outside the commands
        self.push_criteria();
        let r = self.run.as_ref().expect("a live solution");
        r.more(
            budget,
            self.case.stopping.clone(),
            self.case_of_run().reports_with_parameters(),
            self.case.scenes.clone(),
            self.case.solver.numerics.clone(),
            self.case.residual_normalisation(),
        )
    }

    /// Clear the latest run's solution, as STAR-CCM+'s Clear Solution: with `fields` the flow in
    /// memory goes, so the next run starts from the initial conditions as a new run; `history`
    /// is what the plots and monitors show (samples, residuals, report histories), which then
    /// start again while the run goes on with its flow. The history goes with the flow it was
    /// computed from, so clearing the fields clears it too. The run's folder on disk stays.
    /// Returns the run's number.
    pub fn clear_solution(&mut self, fields: bool, history: bool) -> Result<u64, String> {
        if self.running() {
            return Err("a run is going: stop it first (run.stop)".into());
        }
        let Some(r) = self.run.as_ref() else {
            return Err("there is no solution to clear".into());
        };
        match (fields, history) {
            (false, false) => Err("nothing to clear: give fields, history or both".into()),
            (true, false) => Err("the history goes with the flow it was computed from: clear the fields and the history together, or keep the fields and clear the history only".into()),
            (true, true) => {
                self.run = None;
                self.opened = None;
                Ok(self.run_id)
            }
            (false, true) => {
                r.clear_history();
                Ok(self.run_id)
            }
        }
    }
}

/// "a, b and c".
fn join_and(items: &[&str]) -> String {
    match items {
        [] => String::new(),
        [one] => one.to_string(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// A saved state opened for looking at.
#[derive(Clone)]
pub struct OpenedState {
    pub state: crate::states::SavedState,
    /// The folder it was listed from.
    pub folder: PathBuf,
    pub fields: Arc<fluidcraft_post::FieldSet>,
}

impl Session {
    /// The case's output folder: `tunnel.out`, relative to the case file's folder (or the
    /// working folder, or `unsaved_output_root`, when the case has no file).
    pub fn output_dir(&self) -> PathBuf {
        self.output_dir_of(self.case_path.as_deref())
    }

    /// The case's output folder if its file were `file`.
    pub(crate) fn output_dir_of(&self, file: Option<&Path>) -> PathBuf {
        let out = &self.case.tunnel.out;
        match file.and_then(Path::parent) {
            Some(base) if out.is_relative() => base.join(out),
            None if out.is_relative() => match &self.unsaved_output_root {
                Some(root) => root.join("Untitled").join(out),
                None => out.clone(),
            },
            _ => out.clone(),
        }
    }

    /// What to call when something that goes on in the background has news.
    pub(crate) fn notifier(&self) -> Arc<dyn Fn() + Send + Sync> {
        self.notify.clone()
    }

    /// Whether the case's plots, Report values and exports read its newest stored run: the case
    /// has a file and the session has had no run since it was opened, so a case opened again
    /// shows the history of its latest run, as STAR-CCM+ and Fluent show a saved simulation's
    /// monitors. Not once a run's solution is cleared here (its plots start again), nor for a
    /// new case that has no file yet, until a study has made runs of it.
    pub fn reads_stored_run(&self) -> bool {
        self.run.is_none() && self.run_dir.is_none() && (self.case_path.is_some() || self.all_made().iter().any(|r| r.0 == self.case_no))
    }

    /// Whether the case's study is making the stored run `run` now, so its values are those so far.
    pub fn study_makes(&self, run: &crate::report::StoredRun) -> bool {
        run.manifest.finished_ms.is_none() && self.study.as_ref().is_some_and(|h| h.makes(&run.dir))
    }

    /// The stored run a command reads: run `n` of results.list when given, else the newest one
    /// while the session reads it ([`Session::reads_stored_run`]). None: the command reads the
    /// session's own run, or there is no run at all. Its values are those of the reports as the case
    /// has them now ([`crate::report::StoredRun::read_by`]).
    pub fn stored_run(&self, n: Option<u32>) -> Result<Option<crate::report::StoredRun>, String> {
        let found = match n {
            Some(n) => Some(crate::report::StoredRun::find(&self.output_dir(), Some(n))?),
            None if self.reads_stored_run() => self.newest_run().and_then(|(n, _)| crate::report::StoredRun::find(&self.output_dir(), Some(n)).ok()),
            None => None,
        };
        Ok(found.map(|run| run.read_by(&self.case)))
    }

    /// A snapshot of every zone and field of the current run now, also after it has ended (until
    /// the next run starts). Waits for the solver; `run.request_fields()` asks without waiting.
    pub fn fields(&self) -> Result<Arc<fluidcraft_post::FieldSet>, String> {
        if let Some(o) = &self.opened {
            return Ok(o.fields.clone());
        }
        self.run.as_ref().ok_or("nothing has been run yet: start a run first, or open a saved state (results.states, results.open)")?.fields()
    }

    /// The saved fields of run `run` (its number in `results.list`) at time step `step`, or its
    /// latest saved fields: the solution history, for looking at a run's time steps after it.
    pub fn load_fields(&self, run: u32, step: Option<u64>) -> Result<Arc<fluidcraft_post::FieldSet>, String> {
        crate::fields::load(&self.output_dir(), run, step).map(Arc::new)
    }

    /// Time step and flow-through time (s) of a run of the case with its part
    /// ([`crate::run::timing`]); `None` without a part and for a steady run.
    pub fn timing(&self) -> Option<(f64, f64)> {
        crate::run::timing(&self.case, self.part.as_ref().map(|p| p.size.map(|v| v * self.case.tunnel.scale)))
    }

    /// How the next run saves its fields: `history_every_s` of run.start when given (every so
    /// many simulated seconds, keeping all), else the case's setting (run.save_fields).
    pub fn save_fields(&self) -> fluidcraft_case::results::SaveFieldsSettings {
        match self.history_every {
            Some(h) => fluidcraft_case::results::SaveFieldsSettings::sim_seconds(h),
            None => self.case.solver.save_fields(),
        }
    }

    /// The part's bounding box in metres (None without a part, or when it cannot be read).
    pub fn part_box(&self) -> Option<([f64; 3], [f64; 3])> {
        self.part.as_ref()?;
        let tris = fluidcraft::tunnel::read_part(&self.case.in_lab().tunnel_opts()).ok()?;
        let s = self.case.tunnel.scale;
        let (lo, hi) = TriMesh::new(tris).aabb();
        Some((lo.map(|v| v * s), hi.map(|v| v * s)))
    }

    /// The part as every solver takes it (triangles in metres on their named surfaces), for
    /// reference values and frontal areas. None without a part, when a finite-volume case meshes
    /// a mesh file (which holds the geometry instead), or when the part cannot be read.
    pub fn part_geometry(&self) -> Option<Arc<fluidcraft::reference::PartGeometry>> {
        self.part.as_ref()?;
        case_part_geometry(&self.case)
    }

    /// The reference values the case's reports take, as a run of the case as set up now takes
    /// them (the part's frontal area along X and reference length, the fluid's density, the
    /// inlet speed), with the values of the reports that need no run (frontal areas). None
    /// without a part, unless a finite-volume case meshes a mesh file (1 m², 1 m then).
    pub fn report_context(&self) -> Option<fluidcraft::case::ReportContext> {
        let part = self.part_geometry();
        let ctx = if self.case.solver.method.is_fv() {
            crate::fv::context(&self.case, part.as_ref().map(|g| (g.lo, g.hi)))
        } else {
            let r = part.as_ref()?.reference();
            let o = &self.case.tunnel;
            fluidcraft::case::ReportContext::new(o.rho, o.speed, r.frontal_area, r.length)
        };
        let statics = part.map(|g| fluidcraft::reference::static_values(&self.case.reports, &g)).unwrap_or_default();
        Some(ctx.with_statics(statics.iter().map(|(n, v)| (n.as_str(), *v))))
    }

    fn result_writer(&self) -> Result<fluidcraft_case::results::RunWriter, String> {
        use fluidcraft_case::results::{Column, RunManifest, RunWriter};
        let mut m = RunManifest::new(0, self.case.solver.method.name());
        m.fluidcraft_version = env!("CARGO_PKG_VERSION").into();
        m.case_file = self.runs_of.clone().or_else(|| self.case_path.clone());
        let read = self.files();
        (m.shape, m.files) = (read.shape, read.others);
        m.variant = self.variant.clone();
        // the reference values the run's coefficients divide by, for reading the run back
        m.reference = self.report_context().map(|c| run_reference(&c, &self.case));
        // moments about the origin of the part's frame
        m.columns = ["Fx", "Fy", "Fz"]
            .iter()
            .map(|n| Column { name: n.to_string(), unit: "N".into() })
            .chain([Column { name: "Cd".into(), unit: "-".into() }])
            .chain(["Mx", "My", "Mz"].iter().map(|n| Column { name: n.to_string(), unit: "N m".into() }))
            .chain(probe_columns(&self.case.reports))
            .chain(load_columns(&self.case.reports))
            .chain(courant_columns(&self.case))
            .collect();
        let toml = self.case.to_toml().map_err(|e| e.to_string())?;
        let out = self.output_dir();
        RunWriter::create(&out, m, &toml).map_err(|e| {
            format!("the results folder {} could not be made: {e}; choose a folder that can be written to, as an absolute path: case.set {{\"out\": \"<an absolute folder>\"}}", absolute(&out).display())
        })
    }
}

/// The part of `case` as [`Session::part_geometry`] gives it, from the case alone: read from the
/// case's part files (once, then shared), without asking whether the session has the part loaded.
pub(crate) fn case_part_geometry(case: &Case) -> Option<Arc<fluidcraft::reference::PartGeometry>> {
    if case.solver.method.is_fv() && mesh_from_file(case) {
        return None;
    }
    let plain = case.plain_part();
    fluidcraft::reference::part_geometry(&case.in_lab().tunnel_opts(), plain.as_ref().map(|(n, s)| (n.as_str(), s.as_slice()))).ok()
}

/// Whether the case's active mesh is a mesh file, which holds the geometry instead of the part.
fn mesh_from_file(case: &Case) -> bool {
    matches!(case.active_mesh().map(|m| &m.kind), Some(fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::File { .. } }))
}

/// The reference values of `ctx` as a run folder keeps them, with the pressure and viscosity
/// a live snapshot of `case` takes ([`crate::fields::pressure_and_viscosity`]) and the values of
/// those of the case's reports that need no run.
pub(crate) fn run_reference(ctx: &fluidcraft::case::ReportContext, case: &Case) -> fluidcraft_case::results::RunReference {
    let (pressure, viscosity) = crate::fields::pressure_and_viscosity(case);
    let reports = &case.reports;
    fluidcraft_case::results::RunReference {
        density: ctx.rho,
        speed: ctx.speed,
        area: ctx.frontal_area,
        length: ctx.length,
        pressure: Some(pressure),
        viscosity: Some(viscosity),
        reports: reports.iter().filter(|r| !r.needs_run()).filter_map(|r| ctx.statics.get(&r.name).map(|v| (r.name.clone(), v))).collect(),
    }
}

/// A samples.csv column per point probe ([`fluidcraft::case::probe_specs`] order), named after
/// the first report that reads it.
pub(crate) fn probe_columns(reports: &fluidcraft::case::ObjectList<fluidcraft::case::Report>) -> Vec<fluidcraft_case::results::Column> {
    use fluidcraft::case::{ProbeSpec, ReportKind};
    fluidcraft::case::probe_specs(reports)
        .into_iter()
        .map(|s| {
            let name = reports
                .iter()
                .find(|r| matches!(r.kind, ReportKind::Probe { at, quantity, field: None, at_part: None, .. } if ProbeSpec { at, quantity } == s))
                .map_or_else(|| "probe".to_string(), |r| r.name.clone());
            fluidcraft_case::results::Column { name, unit: s.quantity.unit().into() }
        })
        .collect()
}

/// A samples.csv column per report on named surfaces ([`fluidcraft::case::surface_load_specs`]
/// order): the force (N) or moment (N m) itself, named after the first force or moment report
/// that reads it (a coefficient divides the same column).
pub(crate) fn load_columns(reports: &fluidcraft::case::ObjectList<fluidcraft::case::Report>) -> Vec<fluidcraft_case::results::Column> {
    use fluidcraft::case::{LoadKind, ReportKind};
    fluidcraft::case::surface_load_specs(reports)
        .into_iter()
        .map(|s| {
            let readers: Vec<&fluidcraft::case::Report> = reports.iter().filter(|r| r.surface_load().as_ref() == Some(&s)).collect();
            let plain = readers.iter().find(|r| matches!(r.kind, ReportKind::Force { .. } | ReportKind::Moment { .. })).or(readers.first());
            let unit = match s.load {
                LoadKind::Force { .. } => "N",
                LoadKind::Moment { .. } => "N m",
            };
            fluidcraft_case::results::Column { name: plain.map_or_else(|| "surface load".to_string(), |r| r.name.clone()), unit: unit.into() }
        })
        .collect()
}

/// The samples.csv columns of the flow Courant number (largest, mean), after the loads, for a
/// finite-volume run in time; none for any other run.
pub(crate) fn courant_columns(case: &Case) -> Vec<fluidcraft_case::results::Column> {
    if !crate::fv::writes_courant(case) {
        return vec![];
    }
    [COURANT_MAX, COURANT_MEAN].iter().map(|n| fluidcraft_case::results::Column { name: n.to_string(), unit: "-".into() }).collect()
}

/// The names of the Courant number columns of samples.csv.
pub(crate) const COURANT_MAX: &str = "Maximum Courant number";
pub(crate) const COURANT_MEAN: &str = "Mean Courant number";

impl Drop for Session {
    /// A session that ends normally leaves no recovery file (only a crash does).
    fn drop(&mut self) {
        if let Some(a) = self.autosave.as_mut() {
            a.clear();
        }
    }
}

impl Session {
    /// The newest restart file that reads back whole of run `run` in the output folder, or of the
    /// case's newest run that has one when `run` is `None`: (run number, file, the newer files of
    /// that run that are damaged).
    pub fn latest_restart(&self, run: Option<u32>) -> Result<(u32, fluidcraft_case::restart::RestartInfo, Vec<String>), String> {
        let output = self.output_dir();
        let mut candidates = match run {
            Some(_) => fluidcraft_case::results::list(&output),
            None => self.runs_newest_first(),
        };
        if candidates.is_empty() {
            return Err(format!("no runs in {}", output.display()));
        }
        if let Some(n) = run {
            candidates.retain(|r| r.0 == n);
            if candidates.is_empty() {
                return Err(format!("there is no run {n} (results.list)"));
            }
        }
        for (n, dir) in candidates {
            if let Some((info, _, damaged)) = fluidcraft_case::restart::RestartDir::new(dir.join("restart"), 1).latest() {
                return Ok((n, info, damaged));
            }
        }
        Err(match run {
            Some(n) => format!("run {n} has no restart file to continue from (it saved none, or they are damaged); runs save them as run.autosave says"),
            None => "no run of this case has a restart file to continue from; runs save them as run.autosave says".into(),
        })
    }

    /// The case's newest run that has a restart file, with that file's step: a quick look at the
    /// folder names only (nothing is read), for enabling a "Continue" button.
    pub fn newest_restart(&self) -> Option<(u32, u64)> {
        self.runs_newest_first().into_iter().find_map(|(n, dir)| fluidcraft_case::restart::RestartDir::new(dir.join("restart"), 1).list().last().map(|f| (n, f.step)))
    }
}
