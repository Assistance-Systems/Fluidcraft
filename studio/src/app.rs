//! The main window, laid out like an engineering simulation workbench: a simulation tree
//! with a properties panel on the left, scenes and plots as tabs in the middle, an output
//! window at the bottom and a ribbon on top.

mod nodekeys;
mod ribbonui;
mod selection;
mod settings;
mod workspace;

use crate::meshscene::MeshScene;
use crate::tree::{report_kind_label, solver_choices, tree, Command, NodeId, TreeState};
use crate::viewport::{Highlight, Viewport};
use crate::worker::FromWorker;
use fluidcraft_api::control::Control;
use fluidcraft_api::run::ResidualRow;
use fluidcraft_api::session::Part;
use fluidcraft_api::Session;
use eframe::egui::{self, Color32, RichText, TextureHandle, TextureOptions};
use fluidcraft::case::{
    rest_stands, Basis, Case, Edit, Kind, Logic, MeshKind, Normalisation, ObjectList, PolySource, Precision, Progress, RansModel, RefArea, ReferenceValues, Report, ReportContext,
    ReportKind, RunKind, SceneKind, SolverMethod, StopCriterion, StopKind, TimeScheme, XAxis,
};
use fluidcraft::geometry::Grid;
use fluidcraft::solver::Collision;
use fluidcraft::tunnel::{bytes_per_cell, grids_of, level_cells, level_grids, RefineMode, Sample, TunnelOpts};
use fluidcraft::refine::Criterion;
use fluidcraft_case::resolved::Resolved;
use fluidcraft_case::setup::{Turbulence, WallTreatment};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, Receiver};
use std::sync::Arc;

const UNITS: [(&str, f64); 6] = [("m", 1.0), ("mm", 1e-3), ("cm", 1e-2), ("µm", 1e-6), ("in", 0.0254), ("ft", 0.3048)];

/// What a generated mesh depends on; a change in any of these makes it out of date. `parts`
/// are the case's parts (`[[tunnel.parts]]`), the geometry when there are any.
#[derive(Clone, Debug, PartialEq)]
enum MeshKey {
    /// `refinement`: the refinement settings that decide the starting boxes.
    /// `domain`: the region's domain when you set one, which sizes the tunnel.
    Lattice { stl: PathBuf, scale: f64, parts: Vec<fluidcraft::parts::Part>, cells: usize, collision: Collision, refinement: fluidcraft::tunnel::RefineOpts, domain: Option<fluidcraft_case::setup::Domain>, faces: Option<fluidcraft::tunnel::MeshShape> },
    /// A block mesh spans the tunnel, which is sized from the part and the region's domain.
    Block { stl: PathBuf, scale: f64, parts: Vec<fluidcraft::parts::Part>, cells: [usize; 3], domain: Option<fluidcraft_case::setup::Domain> },
    /// A mesh file with the unit it is read in and a 2D mesh's thickness.
    File { path: PathBuf, unit: fluidcraft::parts::LengthUnit, thickness_2d: Option<f64> },
    /// The mesh of a lifeboat drop made from the sea plan: one sea with the hull cut in
    /// (whole-domain motion), or the sea and the hull zone (overset). `setup` is the setup as
    /// JSON, so any change to it asks for a new mesh.
    Sea { stl: PathBuf, scale: f64, setup: String },
    /// The automated mesh around the part (`fluidcraft_api::fv::automated_mesh`): `setup` is the
    /// setup as JSON, and `source` the mesh's own settings (sizes, layers, refinement zones).
    Auto { stl: PathBuf, scale: f64, parts: Vec<fluidcraft::parts::Part>, setup: String, source: PolySource },
}

impl MeshKey {
    /// Scale from STL units to metres when the mesh is built around the part (its outline
    /// is drawn on sections); `None` for a mesh read from a file.
    fn part_scale(&self) -> Option<f64> {
        match self {
            MeshKey::Lattice { scale, .. } | MeshKey::Block { scale, .. } | MeshKey::Auto { scale, .. } => Some(*scale),
            // the hull is drawn in its starting pose, not where the part file has it
            MeshKey::File { .. } | MeshKey::Sea { .. } => None,
        }
    }
}

/// A mesh made: the settings it was made from, the mesh, and the part in metres.
type BuiltMesh = (MeshKey, Arc<dyn fluidcraft::meshview::MeshDisplay>, Arc<Vec<[[f32; 3]; 3]>>);

/// A mesh made or read, the seconds it took and, for a mesh the case can keep (`mesh.make`), the
/// digest of what it was made from.
type MeshResult = Result<(Arc<dyn fluidcraft::meshview::MeshDisplay>, f64, Option<String>), String>;

/// Which mesh a mesh scene gets.
#[derive(Clone, Copy, PartialEq)]
enum Show {
    /// Made of the settings as they are now, and kept with the case.
    Made,
    /// The generated mesh the case keeps.
    Kept,
    /// The mesh a run made of these settings, for as long as it is in memory. The case does not
    /// keep it.
    OfRun,
}

/// A run's mesh made room for others in memory before a scene showed it.
const MESH_GONE: &str = "the mesh of the run is not in memory any more";
/// How high the strip that explains a property is.
const STRIP_HEIGHT: f32 = 76.0;

struct Run {
    /// The session's number for this run.
    id: u64,
    summary: String,
    device: String,
    /// Step limit from the stopping criteria, if they have one.
    total: Option<usize>,
    samples: Vec<Sample>,
    /// Its samples were cleared (Clear solution, with only the history ticked): the flow stays.
    history_cleared: bool,
    /// Samples of the simplified initialisation run, with times shifted to end at 0 once
    /// the full case starts.
    pre_samples: Vec<Sample>,
    /// Residuals of the full run, in each normalisation a residual plot can show.
    residuals: Vec<ResidualRow>,
    /// The simplified initialisation run is going.
    in_precursor: bool,
    /// Set once the solver is set up.
    ctx: Option<ReportContext>,
    /// The job making the run's mesh, until the solver is set up on it.
    meshing: Option<Arc<fluidcraft_api::meshjob::Job>>,
    mlups: f64,
    /// How a finite-volume run goes, at its latest sample.
    status: Option<fluidcraft_api::run::StepStatus>,
    /// `Some((stopped by the user, reason))` once the run has ended.
    finished: Option<(bool, String)>,
    started: std::time::Instant,
    /// The step the run went on from (Run or Step on its solution), 0 from the start: the time
    /// left counts from it.
    first_step: usize,
    /// The stopping criteria met at the latest check, ticked in the tree.
    met: Vec<String>,
    /// The iteration table the Output window prints, a row about once a second.
    table: fluidcraft_api::run::IterationTable,
    /// The one-click fix of the error that ended the run (a lower under-relaxation, a shorter
    /// time step), as a button in the Output window until it is used.
    fix: Option<fluidcraft::case::Fix>,
    /// What of the case the run has, to send it changes.
    sent: Sent,
}

/// What a run takes of its case as it goes, and its reports after it has ended.
struct Sent {
    stopping: ObjectList<StopCriterion>,
    reports: ObjectList<Report>,
    scenes: ObjectList<fluidcraft::case::Scene>,
    /// What the reports are taken on.
    derived_parts: ObjectList<fluidcraft_case::scene::DerivedPart>,
    field_functions: ObjectList<fluidcraft_case::scene::FieldFunction>,
    parameters: ObjectList<fluidcraft_case::params::Parameter>,
}

impl Sent {
    fn of(c: &Case) -> Sent {
        Sent {
            stopping: c.stopping.clone(),
            reports: c.reports.clone(),
            scenes: c.scenes.clone(),
            derived_parts: c.derived_parts.clone(),
            field_functions: c.field_functions.clone(),
            parameters: c.parameters.clone(),
        }
    }

    fn is_of(&self, c: &Case) -> bool {
        self.stopping == c.stopping
            && self.reports == c.reports
            && self.scenes == c.scenes
            && self.derived_parts == c.derived_parts
            && self.field_functions == c.field_functions
            && self.parameters == c.parameters
    }
}

impl Run {
    /// What a run that is going does before its first step, to read: it makes its mesh, or sets
    /// its solver up. None once it steps, and when it has ended.
    fn preparing(&self) -> Option<String> {
        if self.ctx.is_some() || self.finished.is_some() {
            return None;
        }
        Some(match &self.meshing {
            Some(j) if j.cancelled() => "Stopping the mesher.".into(),
            // (on a large mesh the first guess of the flow takes a while)
            Some(j) if j.over() => "The mesh is made. Setting up the solver and the flow it starts from.".into(),
            Some(j) => {
                let (stage, done) = j.at();
                format!("Making the mesh: {} {:.0} %. The run starts when it is made.", stage.word(), 100.0 * done)
            }
            None => "Setting up the run.".into(),
        })
    }

    /// The step the run goes on to at most. None when nothing limits it, and once it has ended by
    /// itself: the step it came to is then all of it, and "250 / 500 (50 %)" looks half done.
    fn last_step(&self) -> Option<usize> {
        self.total.filter(|n| *n > 0 && !matches!(self.finished, Some((false, _))))
    }
}

pub struct Studio {
    app_icon: TextureHandle,
    /// The case, the part and the run: the same session the commands work on, so the
    /// control channel (AI agents through `fluidcraft-mcp`) changes what the window shows.
    session: Session,
    /// Events of the session's runs, with the run's number.
    run_rx: Receiver<(u64, FromWorker)>,
    control: Option<Control>,
    part: Option<Viewport>,
    /// The STL file `part` shows.
    part_path: Option<PathBuf>,
    part_size: Option<[f64; 3]>,
    /// The part's bounding box as read (STL units).
    part_box: Option<([f64; 3], [f64; 3])>,
    /// The parts (`[[tunnel.parts]]`) `part` shows, so a change to them is seen.
    shown_parts: Vec<fluidcraft::parts::Part>,
    /// The named surfaces each shown part made.
    part_surfaces: crate::partprops::Surfaces,
    /// The part being edited in the properties panel.
    part_draft: crate::partprops::Draft,
    /// The panel of the picked part surface.
    part_surface_draft: crate::partsurface::Draft,
    /// The picked part's feature curves (and surface) drawn in the Geometry view: what they are for.
    feature_view: std::cell::RefCell<Option<(String, crate::viewport::Preview)>>,
    selected: NodeId,
    /// The nodes selected together (Ctrl+click, Shift+click, Ctrl+A), `selected` among them;
    /// empty when one node is ([`crate::selection`]).
    selection: Vec<NodeId>,
    /// Where a Shift+click's range starts: the node last clicked without Shift.
    anchor: Option<NodeId>,
    tabs: Vec<NodeId>,
    active: usize,
    /// How the work area is divided (view state, kept per case), the tab the layout last took as
    /// active, and the pose linked cameras last had.
    layout: crate::layout::Layout,
    layout_active: Option<String>,
    link_sync: crate::layout::LinkSync,
    /// Back and Forward through the selections.
    nav: crate::history_nav::History<NodeId>,
    /// What each case showed last (tabs, selection, folders, layout), kept between sessions.
    view_states: crate::casestate::ViewStates,
    run: Option<Run>,
    slice_xy: Option<TextureHandle>,
    slice_xz: Option<TextureHandle>,
    log: Vec<(bool, String)>,
    /// The Output window's filter, time stamps and cleared lines (view state).
    outlog: crate::outlog::OutLog,
    renaming: Option<(NodeId, String)>,
    focus_rename: bool,
    /// A Paste of a menu waiting for the clipboard's text: its parameters (the region), and when.
    paste_into: Option<(serde_json::Value, std::time::Instant)>,
    /// The filter line above the tree, its chips and the tree's keys.
    tree_filter: crate::treefilter::TreeFilter,
    /// Scroll the tree to the selected node (after an edit made or moved it).
    reveal: bool,
    /// The node whose menu a right-click in a 3D view opened.
    view_menu: Option<(NodeId, Option<String>)>,
    /// The surfaces a list of a panel (a boundary's, a report's) has the mouse over this frame:
    /// the 3D views highlight them instead of what is selected.
    panel_hover: Option<crate::pick::Highlight>,
    /// Part triangles as read (STL units), kept for meshing.
    part_tris: Option<Arc<Vec<[[f64; 3]; 3]>>>,
    /// Those of `part_tris` that are solids which may overlap (buildings from a map).
    part_solids: Vec<std::ops::Range<usize>>,
    /// The same triangles with the surface each belongs to, as the geometry scene shows them.
    part_shown: Option<crate::views3d::PartShown>,
    /// Meshes built or read so far, by mesh name, with the settings they were made from and
    /// the part in metres to outline on their sections (empty when it is not drawn).
    meshes: std::collections::HashMap<String, BuiltMesh>,
    /// What each mesh scene shows and where its camera is, by scene name.
    mesh_scenes: std::collections::HashMap<String, MeshScene>,
    mesh_job: Option<(String, MeshKey, Receiver<MeshResult>)>,
    /// The mesh of a run that was not in memory when a scene asked for it: not asked for again.
    mesh_gone: Option<(String, MeshKey)>,
    /// Where each mesh stands (generated, up to date, its cells), for the tree and the panel.
    mesh_status: crate::meshstatus::MeshStatuses,
    /// What the run found, for the box above the tree, the tree and the Report values table.
    answers: crate::answer::Answers,
    /// The Runs tab.
    runs: crate::runs::RunsTab,
    /// Check mesh: the latest check of each mesh, and the one running.
    mesh_checks: crate::meshcheck::MeshChecks,
    /// The Import mesh window, while it is open.
    mesh_import: Option<crate::meshimport::ImportDialog>,
    /// The NACA airfoil window, while it is open.
    airfoil: Option<crate::meshimport::AirfoilDialog>,
    /// The automated mesh's plan.
    automesh: crate::automesh::Panel,
    /// Field scenes drawn from the run's fields.
    field_views: crate::fieldview::FieldViews,
    scene_editor: crate::scene_editor::SceneEditor,
    /// The derived part panel's field and last values.
    part_panel: crate::derived_parts::Panel,
    field_functions: crate::fieldfunctions::Window,
    /// The setup tree's dialogs (Copy conditions to...).
    setup_dialogs: crate::setupdialogs::Dialogs,
    /// Import part…: the files picked, a unit each.
    import_parts: crate::importdialog::ImportDialog,
    /// The Study tab.
    study: crate::study::StudyTab,
    /// The study that ran in the last frame ([`fluidcraft_api::study::StudyHandle::id`]).
    study_ran: Option<u64>,
    /// Whether a study of the wind comfort was running a frame ago.
    wind_comfort_ran: bool,
    /// The Wind comfort window.
    wind_comfort: crate::windcomfort::WindComfortWindow,
    /// The direction of a study that was opened last.
    one_wind: Option<OneWind>,
    /// The Render in Blender window.
    blender: crate::blender_window::BlenderWindow,
    /// The time bar over the field scenes (playback of the solution history) and Tools > Export animation.
    timebar: crate::timebar::TimeBar,
    /// The ribbon tab picked; None follows the case (Geometry until it has a part).
    ribbon_tab: Option<crate::ribbon::Tab>,
    /// How many lines of the log have been looked at for errors, which open the Output panel.
    output_seen: usize,
    animation: crate::timebar::ExportWindow,
    /// The "Before you run" summary is open.
    preflight: bool,
    /// A command changed the case this frame (it made its own undo point).
    commanded: bool,
    /// The newest restart file of this case's runs (run, step), looked up every few seconds.
    restart_hint: (std::time::Instant, Option<(u32, u64)>),
    /// Run, Step and its count on the toolbar.
    solution: crate::solution::SolutionUi,
    /// Settings fields change the case in place while they are dragged or typed in; when one is
    /// let go the change is made again as a command (journal, undo step, MCP).
    edits: crate::edits::Edits,
    /// A short note in the status bar ("Undo waits until the run stops"), and when it came.
    status_note: Option<(String, std::time::Instant)>,
    /// A copy of the selected report that its reference values (and a frontal area's settings)
    /// are edited on, set through `object.set` when a field is let go; and whether a field of it
    /// is being edited.
    report_draft: (Option<Report>, bool),
    /// A copy of a plot's style being edited in its panel (plot name, style), set with
    /// object.set when the user lets go of the field.
    style_draft: Option<(String, fluidcraft::case::PlotStyle)>,
    /// The XY plots, worked out again when they or the fields change.
    xy_plots: crate::xyplot::XyPlots,
    /// The newest stored run, which a case opened again shows in its plots and Report values
    /// until it runs.
    stored: crate::stored::StoredRuns,
    /// The plot whose data table window is open.
    data_table: Option<String>,
    /// Work lost in a crash, offered back at start: (id, what it is).
    recovery: Vec<(String, String)>,
    recovery_view: crate::recovery_banner::Banner,
    /// Window title shown last (with a star while changes are unsaved).
    title: String,
    palette: crate::palette::Palette,
    glossary: crate::palette::GlossaryWindow,
    /// The user guide, opened by a glossary entry's Read more or Help > User guide.
    guide: crate::help::GuideWindow,
    /// Notices when a run or a job ends.
    notices: crate::notice::Notices,
    /// Help → About FluidCraft is open.
    about_open: bool,
    /// Help > Report a problem, and the question about a crash from last time.
    bug_report: crate::bugreport::BugReport,
    /// Looks for a newer release (Settings > Appearance).
    update_check: crate::updatecheck::UpdateCheck,
    /// The start-up check has been decided (made or switched off).
    update_check_started: bool,
    jobs: crate::manage::JobsWindow,
    units_window: crate::unitswindow::UnitsWindow,
    advisor: crate::advisor::AdvisorWindow,
    versions: crate::manage::VersionsWindow,
    /// Edit > History…: the undo history and the journal.
    history: crate::history::HistoryWindow,
    /// Help > Keyboard shortcuts.
    keys_window: crate::keys::KeysWindow,
    /// Ctrl+S (Ctrl+Shift+S: `true`) waits a frame for the field being typed in to take its value.
    save_next: Option<bool>,
    compare: crate::compare::CompareWindow,
    states: crate::states::StatesWindow,
    /// File > Export flow field…
    export: crate::exportdialog::ExportWindow,
    /// File > Create HTML report…: the scenes it draws and the step they are drawn at.
    report_window: crate::reportdialog::ReportWindow,
    /// Tools > Tables: what each table gave when it was last extracted.
    tables: crate::tables::Tables,
    /// The 3D views drawn on the GPU (geometry scene, render test).
    views3d: crate::views3d::Views3d,
    /// The last cases opened or saved, kept between sessions.
    recent: crate::recent::RecentCases,
    /// The example cases of the start page.
    examples: Vec<crate::examples::Example>,
    /// Tools > Macro: the recording that is going on, the macro being played and the recent ones.
    /// A physics' Models window (right-click a physics > Models…).
    models_window: crate::modelswindow::ModelsWindow,
    macro_rec: Option<crate::macros::Recorder>,
    macro_play: Option<crate::macros::Playing>,
    recent_macros: crate::macros::RecentMacros,
    /// Studio's preferences (mouse style, description strip, open "More settings"), kept between sessions.
    prefs: crate::prefs::Prefs,
    /// Tools > Options… is open.
    options_open: bool,
    /// Settings: every preference of Studio, a page per kind.
    settings: settings::Settings,
    /// Enter or a double-click asked for the first field of the selected node, and waits for one.
    activating: Option<crate::defaultact::Wait>,
    /// Which tree nodes carry the "changed by you" and "not up to date" marks.
    mark_cache: crate::icons::MarkCache,
    /// The word the description strip shows (it keeps the last one until another is hovered).
    strip_term: Option<&'static str>,
    newcase: crate::newcase::NewCaseDialog,
    import_settings: crate::settingsimport::ImportDialog,
    /// The start page fills the window (at start without a case, and from File > Start page).
    start_page: bool,
    /// The last error while the start page was up, shown on it (the log is not).
    start_error: Option<String>,
    /// Asking whether to save unsaved changes before doing this.
    ask_save: Option<Pending>,
}

/// Something that replaces the case, waiting for the answer to "save changes first?".
#[derive(Clone, Debug)]
enum Pending {
    /// Open the New case dialog with this template picked (`None`: the empty case).
    NewCase(Option<usize>),
    /// Open this case file (`None`: ask which).
    Open(Option<PathBuf>),
    /// Show the flow of one direction of the case's study of the wind comfort: its case, and where the wind is from.
    Wind(PathBuf, String),
    /// Go from there to the study, whose case this is.
    WindStudy(PathBuf),
    /// Make this case.
    Create(crate::newcase::Create),
}

/// One direction of a study of the wind comfort, opened as the case it was run as ([`Pending::Wind`]).
struct OneWind {
    case: PathBuf,
    /// Where the wind is from, in words.
    from: String,
    /// The case of the study, if it is in a file.
    study: Option<PathBuf>,
}

/// What field scenes are placed and coloured by, owned (see [`Studio::scene_context`]).
struct SceneContext {
    catalog: Vec<fluidcraft_post::FieldInfo>,
    surfaces: Vec<String>,
    parts: Vec<(String, &'static str, bool)>,
    centre: [f64; 3],
    size: f64,
    speed: f64,
    domain: Option<([f64; 3], [f64; 3])>,
    ranges: Vec<(String, f64, f64)>,
    reports: Vec<(String, String)>,
    symmetry: Vec<(fluidcraft_case::scene::MirrorAxis, bool)>,
    inlets_inside: Option<Vec<String>>,
}

impl SceneContext {
    fn editor(&self) -> crate::scene_editor::Context<'_> {
        crate::scene_editor::Context {
            catalog: &self.catalog,
            surfaces: &self.surfaces,
            parts: &self.parts,
            centre: self.centre,
            size: self.size,
            speed: self.speed,
            domain: self.domain,
            ranges: &self.ranges,
            reports: &self.reports,
            symmetry: &self.symmetry,
            inlets_inside: self.inlets_inside.as_deref(),
        }
    }
}

/// Put a case that was just made with the default objects on the pressure-based finite-volume
/// solver (and its automated mesh), the established engineering method, and count it as saved.
fn start_on_fv(session: &mut Session) {
    session.case = fluidcraft::case::Case::starting(Default::default());
    session.refresh_auto();
    session.mark_saved();
}

impl Studio {
    pub fn new(cc: &eframe::CreationContext<'_>, start: Option<PathBuf>) -> Studio {
        // ✓, ⚠, → and the other signs egui's fonts lack
        crate::fonts::install(&cc.egui_ctx);
        let (tx, run_rx) = channel();
        let repaint = cc.egui_ctx.clone();
        let mut session = Session::new(Arc::new(|| {}));
        // a case that was never saved writes its results to Documents, not to the working folder
        session.unsaved_output_root = crate::examples::own_folder().map(|d| d.join("FluidCraft"));
        if fluidcraft_api::recovery::autosave_wanted() {
            session.enable_autosave(fluidcraft_api::recovery::recovery_dir());
        }
        session.tap = Some(Arc::new(move |id, e| {
            let _ = tx.send((id, e));
            repaint.request_repaint();
        }));
        // a person's first case runs on the finite-volume solver; the lattice method is one pick away
        start_on_fv(&mut session);
        let first = session.case.scenes.get(0).map(|s| NodeId::obj(Kind::Scene, &s.name));
        let wake = cc.egui_ctx.clone();
        let control = match std::env::var("FLUIDCRAFT_CONTROL").as_deref() {
            Ok("off") | Ok("0") => None,
            _ => {
                let port = std::env::var("FLUIDCRAFT_CONTROL_PORT").ok().and_then(|p| p.parse().ok());
                Some(Control::start(port, Arc::new(move || wake.request_repaint())))
            }
        };
        let mut log = vec![];
        let control = match control {
            Some(Ok(c)) => {
                log.push((false, format!("AI agents can drive this window through fluidcraft-mcp (control port {})", c.port)));
                Some(c)
            }
            Some(Err(e)) => {
                log.push((true, format!("control channel for AI agents not opened: {e}")));
                None
            }
            None => None,
        };
        crate::unitswindow::load(cc.storage);
        crate::preflight::load_speeds(cc.storage);
        // Use a 2x raster for the 40-point start page icon.
        let icon = eframe::icon_data::from_png_bytes(include_bytes!("../../site/assets/app-80.png")).expect("invalid embedded Studio header icon");
        let image = egui::ColorImage::from_rgba_unmultiplied([icon.width as usize, icon.height as usize], &icon.rgba);
        let mut s = Studio {
            app_icon: cc.egui_ctx.load_texture("FluidCraft Studio", image, TextureOptions::LINEAR),
            session,
            run_rx,
            control,
            part: None,
            part_path: None,
            part_size: None,
            part_box: None,
            shown_parts: vec![],
            part_surfaces: Default::default(),
            part_draft: Default::default(),
            part_surface_draft: Default::default(),
            feature_view: Default::default(),
            selected: NodeId::Part,
            selection: vec![],
            anchor: None,
            tabs: first.into_iter().collect(),
            active: 0,
            layout: Default::default(),
            layout_active: None,
            link_sync: Default::default(),
            nav: Default::default(),
            view_states: crate::casestate::ViewStates::load(cc.storage),
            run: None,
            slice_xy: None,
            slice_xz: None,
            log,
            renaming: None,
            paste_into: None,
            tree_filter: Default::default(),
            outlog: Default::default(),
            focus_rename: false,
            reveal: false,
            view_menu: None,
            panel_hover: None,
            part_tris: None,
            part_solids: vec![],
            part_shown: None,
            meshes: Default::default(),
            mesh_scenes: Default::default(),
            mesh_job: None,
            mesh_gone: None,
            mesh_status: Default::default(),
            answers: Default::default(),
            runs: Default::default(),
            mesh_checks: Default::default(),
            mesh_import: None,
            airfoil: None,
            automesh: Default::default(),
            field_views: crate::fieldview::FieldViews::new(cc),
            scene_editor: Default::default(),
            part_panel: Default::default(),
            field_functions: Default::default(),
            setup_dialogs: Default::default(),
            import_parts: Default::default(),
            study: Default::default(),
            study_ran: None,
            wind_comfort_ran: false,
            wind_comfort: Default::default(),
            one_wind: None,
            blender: Default::default(),
            timebar: Default::default(),
            ribbon_tab: None,
            output_seen: 0,
            animation: Default::default(),
            preflight: false,
            commanded: false,
            restart_hint: (std::time::Instant::now() - std::time::Duration::from_secs(60), None),
            solution: Default::default(),
            edits: Default::default(),
            status_note: None,
            report_draft: (None, false),
            style_draft: None,
            xy_plots: Default::default(),
            stored: Default::default(),
            data_table: None,
            recovery: vec![],
            recovery_view: Default::default(),
            title: String::new(),
            palette: Default::default(),
            glossary: Default::default(),
            guide: Default::default(),
            notices: Default::default(),
            about_open: false,
            bug_report: Default::default(),
            update_check: Default::default(),
            update_check_started: false,
            jobs: Default::default(),
            units_window: Default::default(),
            advisor: Default::default(),
            versions: Default::default(),
            history: Default::default(),
            keys_window: Default::default(),
            save_next: None,
            compare: Default::default(),
            states: Default::default(),
            export: Default::default(),
            report_window: Default::default(),
            tables: Default::default(),
            views3d: crate::views3d::Views3d::new(cc),
            recent: crate::recent::RecentCases::load(cc.storage),
            examples: crate::examples::find(),
            models_window: Default::default(),
            macro_rec: None,
            macro_play: None,
            recent_macros: crate::macros::RecentMacros::load(cc.storage),
            prefs: crate::prefs::Prefs::load(cc.storage),
            options_open: false,
            settings: Default::default(),
            activating: None,
            mark_cache: Default::default(),
            strip_term: None,
            newcase: Default::default(),
            import_settings: Default::default(),
            start_page: start.is_none(),
            start_error: None,
            ask_save: None,
        };
        crate::theme::apply(&cc.egui_ctx, s.prefs.theme);
        if let Ok(r) = s.exec("template.list", serde_json::json!({})) {
            s.newcase = crate::newcase::NewCaseDialog::new(crate::newcase::offered(crate::newcase::forms(&r)));
        }
        // a new case starts at Draft: the first run gives a rough answer in minutes (part of
        // the new case, so not an unsaved change)
        if fluidcraft::preflight::set_level(&mut s.session.case, fluidcraft::preflight::Level::Draft).is_ok() {
            let mut c = s.session.case.clone();
            c.sync_setup();
            s.session.saved = c;
            // the level is part of the new case, not a field's edit to make a command of
            s.edits.rebase(&s.session.case);
        }
        if let Ok(r) = s.exec("recovery.list", serde_json::json!({})) {
            for i in r["recovered"].as_array().into_iter().flatten() {
                let file = i["case_path"].as_str().map(|p| Path::new(p).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).unwrap_or_else(|| "an unsaved case".into());
                let when = i["saved_at_ms"].as_u64().map(|ms| {
                    let ago = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(ms).saturating_sub(ms) / 1000;
                    format!(", {} ago", fmt_time(ago as f64))
                });
                // (the last change is a command name, for agents: it says nothing to someone choosing)
                s.recovery.push((i["id"].as_str().unwrap_or("").to_string(), format!("{file}{}", when.unwrap_or_default())));
            }
        }
        if let Some(p) = start {
            s.open_path(p);
        }
        s
    }

    fn info(&mut self, m: impl Into<String>) {
        self.log.push((false, m.into()));
    }

    /// Say `m` in the status bar for a few seconds (and in the log).
    fn note(&mut self, m: impl Into<String>) {
        let m = m.into();
        self.info(m.clone());
        self.status_note = Some((m, std::time::Instant::now()));
    }

    fn error(&mut self, m: impl Into<String>) {
        let m = m.into();
        if self.start_page {
            self.start_error = Some(m.clone());
        }
        self.log.push((true, m));
    }

    /// Open a file given at start or dropped on the window: an STL file is the case's part (or
    /// one more part of a case made of parts), a 3MF, STEP or SolidCraft file comes in as a part
    /// of a wind tunnel case, and a case file opens as the case (after asking to save changes).
    /// No part is added while a run is going, as the set-up is locked then. A file that is
    /// refused says why, also on the start page.
    fn open_path(&mut self, p: PathBuf) {
        let ext = p.extension().map(|e| e.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
        let name = p.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
        if matches!(ext.as_str(), "stl" | "3mf" | "step" | "stp" | "sc") && self.running() {
            self.error(format!("stop the run to add a part ({name})"));
            return;
        }
        // the parts commands edit a wind tunnel's parts, which a case of the setup tree has not
        let tunnel = !crate::setuptree::is_setup_case(&self.session.case) || !self.session.case.tunnel.parts.is_empty();
        match ext.as_str() {
            "stl" => self.load_stl(&p),
            "3mf" | "step" | "stp" | "sc" if !tunnel => {
                self.error(format!("{name} was not added: STEP, 3MF and SolidCraft parts go into a wind tunnel case, and this case is set up in the setup tree"));
            }
            "3mf" | "step" | "stp" => self.add_part_file(p, None, false),
            "sc" => self.add_part_file(p, None, true),
            _ => self.open_case_file(p, &name),
        }
    }

    /// A dropped file that is not a part: when it reads as a case, ask to save changes and open
    /// it; anything else (a folder, a picture, a mesh of another kind) gives its error at once,
    /// without the question.
    fn open_case_file(&mut self, p: PathBuf, name: &str) {
        // a case file is small text: a large file is not read only to find it is no case
        const LARGEST_CASE: u64 = 64 << 20;
        if !std::fs::metadata(&p).is_ok_and(|m| m.is_file() && m.len() <= LARGEST_CASE) {
            self.error(format!("{name}: Studio opens case files, and STL, 3MF, STEP and SolidCraft (.sc) files as parts"));
            return;
        }
        match Case::load(&p) {
            Ok(_) => self.ask(Pending::Open(Some(p))),
            Err(e) => self.error(format!("{}: {e}", p.display())),
        }
    }

    /// Import an STL file the user picked or dropped: the part of a wind tunnel, or one more
    /// part of a wind tunnel made of parts (also in the setup tree).
    fn load_stl(&mut self, p: &Path) {
        if !self.session.case.tunnel.parts.is_empty() {
            self.add_part_file(p.to_path_buf(), None, false);
            return;
        }
        self.load_stl_as(p, true)
    }

    /// Read and show a part. `guess_units`: switch to millimetres for a large part (not when
    /// an agent imported it, which set the unit itself). A case with parts shows its parts,
    /// made from their sources (a parametric part is rebuilt by SolidCraft); `p` is then the
    /// case file.
    fn load_stl_as(&mut self, p: &Path, guess_units: bool) {
        let from_parts = !self.session.case.tunnel.parts.is_empty();
        // parts made again (a change, an undo, an agent) while a part is shown
        let remade = from_parts && self.part.is_some();
        self.shown_parts = self.session.case.parts_in_lab().into_owned();
        self.part_surfaces.clear();
        let read = if from_parts {
            // the parts in metres where they stand, shown in the case's unit as an STL part is
            let parts = &self.shown_parts;
            let k = 1.0 / self.session.case.tunnel.scale;
            fluidcraft::parts::surface(parts, Path::new(".")).map(|s| {
                let names = parts.iter().map(|q| {
                    let head = format!("{}/", q.name);
                    (q.name.clone(), s.groups.iter().filter(|g| g.starts_with(&head)).cloned().collect())
                });
                (names.collect(), s.tris.into_iter().map(|t| t.map(|v| v.map(|c| c * k))).collect::<Vec<_>>(), s.tri_group, s.groups, s.solids)
            })
        } else {
            // an STL file's solids, each named: the surfaces of its part when the setup lists them
            fluidcraft::stl::read_stl_solids(p)
                .map(|solids| {
                    let (mut tris, mut tri_group, mut groups) = (vec![], vec![], Vec::<String>::new());
                    for (name, t) in solids {
                        let name = fluidcraft::model::face_name(&name);
                        let g = groups.iter().position(|n| *n == name).unwrap_or_else(|| {
                            groups.push(name);
                            groups.len() - 1
                        });
                        tri_group.extend(std::iter::repeat_n(g as u32, t.len()));
                        tris.extend(t);
                    }
                    (Default::default(), tris, tri_group, groups, vec![])
                })
                .map_err(|e| e.to_string())
        };
        let read = read.map(|(names, tris, tri_group, groups, solids)| {
            self.part_surfaces = names;
            self.part_solids = solids;
            (tris, tri_group, groups)
        });
        match read {
            Ok((tris, tri_group, groups)) if !tris.is_empty() => {
                let v = Viewport::new(&tris, &tri_group);
                let mesh = fluidcraft::geometry::TriMesh::new(tris.clone());
                let (lo, hi) = mesh.aabb();
                let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
                self.part_size = Some(size);
                self.part_box = Some((lo, hi));
                // CAD exports are usually in millimetres: a part larger than 20 "metres" almost
                // certainly is one, so start from mm (the user can change it)
                if guess_units && !from_parts && self.session.case.tunnel.scale == 1.0 && size.iter().cloned().fold(0.0, f64::max) > 20.0 {
                    self.session.case.tunnel.scale = 1e-3;
                    self.info("part looks like it is in millimetres; units set to mm");
                }
                if from_parts {
                    let made = match self.session.case.tunnel.parts.len() {
                        1 => "the case's part".to_string(),
                        n => format!("the case's {n} parts"),
                    };
                    self.info(format!("made {made} ({} triangles)", tris.len()));
                } else {
                    self.info(format!("loaded {} ({} triangles)", p.display(), tris.len()));
                }
                self.session.part = Some(Part { path: p.to_path_buf(), triangles: tris.len(), size });
                self.part = Some(v);
                self.part_path = Some(p.to_path_buf());
                let tris = Arc::new(tris);
                self.part_shown = Some(crate::views3d::PartShown { tris: tris.clone(), tri_surface: Arc::new(tri_group), surfaces: Arc::new(groups), plain: !from_parts });
                self.part_tris = Some(tris);
                self.meshes.clear();
                if !from_parts {
                    self.session.case.tunnel.stl = p.to_path_buf();
                }
                if remade {
                    // show the change, and keep what is picked while it is there
                    self.show_geometry();
                    if !self.selected.exists(&self.session.case) {
                        self.selected = crate::setuptree::part_node(&self.session.case);
                    }
                } else {
                    self.views3d.replace_part();
                    let picked = std::mem::replace(&mut self.selected, NodeId::Solver);
                    if let Some(sc) = self.session.case.scenes.iter().find(|s| s.kind == SceneKind::Geometry) {
                        let n = NodeId::obj(Kind::Scene, &sc.name);
                        self.open_tab(n);
                    }
                    // a part picked in the tree stays picked
                    self.selected = if matches!(picked, NodeId::TunnelPart(_)) && picked.exists(&self.session.case) {
                        picked
                    } else {
                        crate::setuptree::part_node(&self.session.case)
                    };
                }
                self.start_page = false;
            }
            Ok(_) => self.error(format!("{}: no triangles", p.display())),
            Err(e) => self.error(format!("{}: {e}", p.display())),
        }
    }

    fn clear_part(&mut self) {
        self.part = None;
        self.part_path = None;
        self.part_size = None;
        self.part_box = None;
        self.part_tris = None;
        self.part_solids.clear();
        self.part_shown = None;
        self.shown_parts.clear();
        self.part_surfaces.clear();
        self.meshes.clear();
    }

    /// Bring the window in line with the session after AI agents changed it through the
    /// control channel.
    fn after_agent(&mut self) {
        let shown = self.part_path.clone();
        // a case with parts has one path for them all: a change to the parts, or to a frame that one is
        // placed in, is seen by itself
        let parts_changed = *self.session.case.parts_in_lab() != self.shown_parts[..];
        match self.session.part.as_ref().map(|p| p.path.clone()) {
            None if shown.is_some() => self.clear_part(),
            Some(p) if shown.as_ref() != Some(&p) || parts_changed => self.load_stl_as(&p, false),
            _ => {}
        }
        // an agent cleared the solution (run.clear) or started a new case
        if self.session.run.is_none() && self.run.is_some() {
            self.forget_run();
        }
        self.tabs.retain(|t| t.exists(&self.session.case));
        self.active = self.active.min(self.tabs.len().saturating_sub(1));
        if !self.selected.exists(&self.session.case) {
            self.selected = crate::setuptree::home(&self.session.case);
        }
        // what loading the part set (its units, its file) follows the command: not a field's edit
        self.edits.rebase(&self.session.case);
    }

    /// Follow the commands an agent has given: another case, plots and scenes it added, a part it
    /// picked, each with its line in the Output.
    fn agent_did(&mut self, done: Vec<fluidcraft_api::control::Done>) {
        self.commanded = true;
        self.edits.rebase(&self.session.case);
        let worked = |c: &[&str]| done.iter().any(|d| d.error.is_none() && c.contains(&d.command.as_str()));
        // (a new case has no solution, and its output folder may hold the runs of another)
        let opened = worked(&["case.open", "recovery.open"]);
        if opened || worked(&["case.new", "template.apply"]) {
            self.reset_case_views();
        }
        // the plots and scenes the agent added, not those of a whole case it opened or made
        let added: Vec<NodeId> = done
            .iter()
            .filter(|d| matches!(d.command.as_str(), "monitor.add" | "scene.add" | "object.duplicate"))
            .filter_map(|d| d.touched.as_ref())
            .filter_map(|t| t.kind.filter(|k| matches!(k, Kind::Monitor | Kind::Scene)).map(|k| NodeId::obj(k, &t.name)))
            .collect();
        // an agent that only looks around leaves you the start page
        let changed = done.iter().any(|d| d.error.is_none() && fluidcraft_api::find(&d.command).is_none_or(|c| !c.read_only));
        // the last part the agent added, to select as the tree's menu does, or the part it
        // renamed while it was selected
        let named = |c: &str| done.iter().rev().filter(|d| d.command == c && d.error.is_none()).find_map(|d| d.node.clone());
        let lost = matches!(self.selected, NodeId::TunnelPart(_)) && !self.selected.exists(&self.session.case);
        let new_part = named("parts.add").or(named("parts.rename").filter(|_| lost));
        for d in done {
            // the line keeps the node the command was about, so a click on it selects it
            let node = d
                .touched
                .as_ref()
                .and_then(|t| t.kind.map(|k| NodeId::obj(k, &t.name)))
                .or_else(|| d.node.as_deref().and_then(|n| crate::setuptree::node_of(&self.session.case, n)));
            match d.error {
                None => self.info(format!("agent: {}", d.command)),
                Some(e) => self.error(format!("agent: {} failed: {e}", d.command)),
            }
            if let Some(n) = node {
                self.outlog.set_node(self.log.len() - 1, n);
            }
        }
        self.after_agent();
        if opened {
            self.show_kept_solution();
        }
        // show the case the agent works on, and the plots and scenes it adds, as the tree's
        // menus do, so you can watch what it makes
        self.start_page &= !changed;
        // (unless a later command of the same frame renamed or deleted it)
        let added: Vec<NodeId> = added.into_iter().filter(|n| n.exists(&self.session.case)).collect();
        for n in added {
            self.open_tab(n);
            self.reveal = true;
        }
        if let Some(n) = new_part.and_then(|n| crate::setuptree::node_of(&self.session.case, &n)).filter(|n| n.exists(&self.session.case)) {
            self.selected = n;
            self.reveal = true;
        }
    }

    /// Log the notes a command's result has.
    fn notes(&mut self, r: &serde_json::Value) {
        for n in r["notes"].as_array().into_iter().flatten().chain([&r["note"]]).filter_map(|n| n.as_str()) {
            self.info(upper_first(n));
        }
    }

    /// Drop the previous case's cached results and cameras only after a successful switch.
    fn reset_case_views(&mut self) {
        self.run = None;
        self.notices.case_changed();
        self.slice_xy = None;
        self.slice_xz = None;
        self.clear_part();
        self.mesh_scenes.clear();
        self.mesh_import = None;
        self.airfoil = None;
        self.mesh_checks = Default::default();
        self.mesh_status = Default::default();
        self.answers = Default::default();
        self.runs = Default::default();
        self.study.reset();
        self.mesh_job = None;
        self.wind_comfort.another_case();
        self.field_views.reset_case();
        self.link_sync.reset();
        self.stored = Default::default();
        self.selection.clear();
        self.anchor = None;
        self.paste_into = None;
        self.strip_term = None;
        // what you looked for in the case before would hide most of this one
        self.tree_filter.clear();
        self.solution.show_numerics = None;
        // plots and quick scenes have the same names in every case, so the tabs of the case before
        // would stay, with nothing in them yet
        self.tabs.clear();
        self.active = 0;
    }

    /// Open a case file (`case.open`, as an agent would), show it, and list it with the recent cases. Whether it
    /// could be opened.
    fn open_case(&mut self, p: &Path) -> bool {
        let shown = self.show_case(p);
        if shown {
            self.recent.push(p);
        }
        shown
    }

    /// [`Studio::open_case`] without the list.
    fn show_case(&mut self, p: &Path) -> bool {
        // what the case now open shows is kept for its next visit
        self.remember_view();
        match self.exec("case.open", serde_json::json!({ "path": p })) {
            Ok(r) => {
                self.notes(&r);
                self.reset_case_views();
                self.after_agent();
                self.selected = crate::setuptree::home(&self.session.case);
                // the tabs, selection, folders and layout the case had when it was last open
                self.restore_view();
                if self.tabs.is_empty() {
                    self.show_geometry();
                }
                self.start_page = false;
                self.info(format!("opened case {}", p.display()));
                self.show_kept_solution();
                true
            }
            Err(e) => {
                self.error(e);
                false
            }
        }
    }

    /// Show the flow of the wind `from` one side, as a study of the wind comfort has run it in `case`.
    fn show_wind(&mut self, case: &Path, from: String) {
        let study = self.session.case_path.clone();
        if !self.show_case(case) {
            return;
        }
        self.one_wind = self.session.case_path.clone().map(|case| OneWind { case, from, study });
        // the window is about the study, and would lie over the flow
        self.wind_comfort.open = false;
        self.show_live_scene();
    }

    /// The direction of a study that the case open now is.
    fn wind_shown(&self) -> Option<&OneWind> {
        self.one_wind.as_ref().filter(|w| self.session.case_path.as_ref() == Some(&w.case))
    }

    /// The solution kept with the case just opened: its field scenes show the last saved fields,
    /// its plots and Report values its newest run.
    fn show_kept_solution(&mut self) {
        self.field_views.load_saved(self.session.output_dir(), self.session.runs_newest_first());
    }

    /// Save the case to a file (`case.save`).
    fn save_case(&mut self, p: &Path) {
        match self.exec("case.save", serde_json::json!({ "path": p })) {
            Ok(r) => {
                self.notes(&r);
                self.recent.push(p);
                self.info(format!("saved case {}", p.display()));
            }
            Err(e) => self.error(e),
        }
    }

    /// Do `p` now, or first ask whether to save unsaved changes.
    fn ask(&mut self, p: Pending) {
        if self.session.dirty() {
            self.ask_save = Some(p);
        } else {
            self.go(p);
        }
    }

    fn go(&mut self, p: Pending) {
        match p {
            Pending::NewCase(pick) => self.newcase.open_at(pick),
            Pending::Create(c) => self.create_case(c),
            Pending::Open(Some(path)) => {
                self.open_case(&path);
            }
            Pending::Wind(case, from) => self.show_wind(&case, from),
            Pending::WindStudy(path) => self.wind_comfort.open = self.open_case(&path),
            Pending::Open(None) => {
                if let Some(path) = rfd::FileDialog::new().add_filter("FluidCraft case", &["toml"]).pick_file() {
                    self.open_case(&path);
                }
            }
        }
    }

    /// "Save changes first?" with Save, Don't save and Cancel.
    fn save_prompt(&mut self, ctx: &egui::Context) {
        let Some(p) = self.ask_save.take() else { return };
        let name = self.session.case_path.as_ref().and_then(|p| p.file_name()).map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "The new case".into());
        let mut answer = None;
        let m = crate::modal::new(ctx, "save first").show(ctx, |ui| {
            ui.set_width(400.0);
            ui.heading("Save changes first?");
            ui.add_space(4.0);
            ui.label(format!("{name} has changes that are not saved. They are lost if you go on without saving."));
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui.button(RichText::new("Save").strong()).clicked() {
                    answer = Some(0);
                }
                if ui.button("Don't save").clicked() {
                    answer = Some(1);
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(2);
                }
            });
        });
        match answer {
            Some(0) => {
                self.save();
                if !self.session.dirty() {
                    self.go(p);
                }
            }
            Some(1) => self.go(p),
            Some(_) => {}
            None if m.should_close() => {}
            None => self.ask_save = Some(p),
        }
    }

    /// Make the case the New case dialog asked for (`case.new` or `template.apply`), and select
    /// the first node that needs input.
    fn create_case(&mut self, c: crate::newcase::Create) {
        let (empty, title, r) = match c {
            crate::newcase::Create::Empty => {
                let r = self.exec("case.new", serde_json::json!({}));
                start_on_fv(&mut self.session);
                (true, String::new(), r)
            }
            crate::newcase::Create::Template(inputs) => {
                let id = inputs["template"].as_str().unwrap_or("").to_string();
                let title = self.newcase.forms.iter().find(|f| f.id == id).map(|f| f.title.clone()).unwrap_or(id);
                (false, title, self.exec("template.apply", serde_json::json!({ "inputs": inputs })))
            }
        };
        let r = match r {
            Ok(r) => r,
            Err(e) => return self.error(format!("new case: {e}")),
        };
        match r["part_not_read"].as_str() {
            // (a STEP file is read by SolidCraft only now)
            Some(e) => self.error(format!("the case was made without its part, which could not be read: {e}")),
            None => self.notes(&r),
        }
        self.reset_case_views();
        self.ribbon_tab = Some(crate::ribbon::Tab::Geometry);
        // a new case starts at Draft: the first run gives a rough answer in minutes (a mesh whose
        // cells the template gave has no fidelity to pick, and keeps them; a study of the wind round
        // buildings has it picked with its other inputs)
        let round_buildings = self.session.case.wind_comfort.is_some();
        if !round_buildings {
            let _ = fluidcraft::preflight::set_level(&mut self.session.case, fluidcraft::preflight::Level::Draft);
        }
        if empty {
            self.session.mark_saved();
        }
        self.after_agent();
        if let Some(g) = self.session.case.scenes.iter().find(|s| s.kind == SceneKind::Geometry).map(|s| NodeId::obj(Kind::Scene, &s.name)) {
            self.open_tab(g);
        }
        self.selected = crate::setuptree::first_input(&self.session.case, self.part.is_some());
        self.reveal = true;
        self.start_page = false;
        // the rest of a study of the wind comfort is in its window: what was done to the tunnel, and the runs
        if round_buildings {
            self.wind_comfort.open = true;
            self.wind_comfort.done("wind_comfort.prepare", &serde_json::json!({"did": r["notes"]}));
        }
        self.info(if empty { "new empty case".to_string() } else { format!("new case from the template \"{title}\"; save it to keep it") });
    }

    /// Run a command of the command layer that the tree or the properties asked for. `select`:
    /// show the node its result names (a new or changed object); otherwise keep the selection
    /// while it exists (a renamed object moves to its new name).
    fn exec_command(&mut self, id: &str, params: serde_json::Value, select: bool) {
        self.reveal = select;
        match self.exec(id, params) {
            Ok(r) => {
                for c in r["changes"].as_array().into_iter().flatten() {
                    let s = |k: &str| c[k].as_str().unwrap_or("").to_string();
                    self.info(format!("{} set to {}: {}", s("field"), s("value"), s("reason")));
                }
                if id == "setup.delete" {
                    self.info(format!("deleted{}", crate::undo::hint(&self.session)));
                }
                let named = r["node"].as_str().and_then(|n| crate::setuptree::node_of(&self.session.case, n));
                // a new plot opens right away (right-click a line probe > Plot along line)
                if let Ok(fluidcraft::case::Touched { kind: Some(k), name, .. }) = serde_json::from_value(r["touched"].clone()) {
                    let n = NodeId::obj(k, &name);
                    if select && id == "plot.add" && n.is_view() {
                        self.open_tab(n);
                    }
                }
                if select || !self.selected.exists(&self.session.case) {
                    if let Some(n) = named.filter(|n| n.exists(&self.session.case)) {
                        if select && !n.is_view() {
                            self.show_properties(n);
                        } else {
                            self.selected = n;
                            self.reveal = true;
                        }
                    }
                }
                self.after_agent();
                self.notes(&r);
            }
            Err(e) => self.error(format!("{id}: {e}")),
        }
    }

    /// Key of the mesh `name` would generate now; `None` if it cannot be shown yet.
    fn mesh_key(&self, name: &str) -> Option<MeshKey> {
        let o = self.session.case.tunnel_opts();
        match &self.session.case.meshes.by_name(name)?.kind {
            MeshKind::Lattice { cells } => Some(MeshKey::Lattice { stl: o.stl, scale: o.scale, parts: o.parts, cells: *cells, collision: o.collision, refinement: o.refinement, domain: o.domain, faces: o.faces.as_ref().map(|f| f.mesh_shape()) }),
            MeshKind::Polyhedral { source: PolySource::Block { cells } } => {
                let domain = self.session.case.setup.regions.get(0).map(|r| r.domain.clone());
                Some(MeshKey::Block { stl: o.stl, scale: o.scale, parts: o.parts, cells: *cells, domain })
            }
            MeshKind::Polyhedral { source: PolySource::File { path, unit, thickness_2d, .. } } => Some(MeshKey::File { path: path.clone(), unit: *unit, thickness_2d: *thickness_2d }),
            MeshKind::Polyhedral { source: source @ PolySource::Automated { .. } } => {
                let mut c = self.session.case.clone();
                c.sync_setup();
                let setup = serde_json::to_string(&c.setup).unwrap_or_default();
                Some(if c.meshes_from_sea_plan() {
                    MeshKey::Sea { stl: o.stl, scale: o.scale, setup }
                } else {
                    MeshKey::Auto { stl: o.stl, scale: o.scale, parts: o.parts, setup, source: source.clone() }
                })
            }
        }
    }

    /// Whether mesh `name` can be built now (a part is needed unless it is read from a file).
    fn can_mesh(&self, name: &str) -> bool {
        if self.running() {
            return false;
        }
        match self.mesh_key(name) {
            Some(MeshKey::File { .. }) => self.mesh_job.is_none(),
            Some(_) => self.mesh_job.is_none() && self.part.is_some(),
            None => false,
        }
    }

    /// Make mesh `name` on a background thread and show it. A finite-volume mesh is made the way
    /// runs make it (`fluidcraft_api::mesh`) and then kept with the case (`mesh.make`, which the
    /// journal records and undo takes back); one that is kept and up to date is shown as it is. A
    /// lattice and an overset drop's meshes are only shown: their solver lays them out at each run.
    fn generate_mesh(&mut self, ctx: &egui::Context, name: &str) {
        if !self.start_mesh_job(ctx, name, Show::Made) {
            return;
        }
        self.info(format!("generating {name}…"));
        // show it in a mesh scene (the open one if it shows this mesh), making one if there is none
        let shows = |s: &fluidcraft::case::Scene| matches!(&s.kind, SceneKind::Mesh { mesh, also } if mesh == name || also.iter().any(|a| a == name));
        let open = match self.tabs.get(self.active) {
            Some(NodeId::Obj(Kind::Scene, n)) => self.session.case.scenes.by_name(n).filter(|s| shows(s)).map(|s| s.name.clone()),
            _ => None,
        };
        match open.or_else(|| self.session.case.scenes.iter().find(|s| shows(s)).map(|s| s.name.clone())) {
            Some(s) => self.open_tab(NodeId::obj(Kind::Scene, &s)),
            // a new scene opens as it is added
            None => {
                let kind = SceneKind::Mesh { mesh: name.to_string(), also: vec![] };
                self.edit(Edit::AddScene { scene: fluidcraft::case::Scene::new(kind.default_name(), kind) });
            }
        }
    }

    /// Make or read mesh `name` on a background thread (see [`Studio::generate_mesh`]), or fetch
    /// one that is there already (`show`). False when it cannot be made now, with the reason in the
    /// output.
    fn start_mesh_job(&mut self, ctx: &egui::Context, name: &str, show: Show) -> bool {
        let Some(key) = self.mesh_key(name) else {
            self.error(format!("\"{name}\" cannot be made: there is no such mesh"));
            return false;
        };
        let tris = self.part_tris.clone();
        let solids = self.part_solids.clone();
        if tris.is_none() && !matches!(key, MeshKey::File { .. }) {
            self.error("import a part first");
            return false;
        }
        let opts = self.session.case.tunnel_opts();
        let mut case = self.session.case.clone();
        // the overset view meshes the solver's mesh: make it this one
        case.solver.mesh = name.to_string();
        case.inlets_follow_the_mesh();
        let file = self.session.case_path.clone();
        let mesh = name.to_string();
        let kept = self.session.case.meshes.by_name(name).and_then(|m| m.generated.clone()).filter(|_| show == Show::Kept);
        let job = key.clone();
        let (tx, rx) = channel();
        let ctx = ctx.clone();
        std::thread::Builder::new()
            .name("mesher".into())
            .spawn(move || {
                let t = std::time::Instant::now();
                let r: Result<(Arc<dyn fluidcraft::meshview::MeshDisplay>, Option<String>), String> = fluidcraft_api::guard::attempt(|| match job {
                    MeshKey::Lattice { cells, .. } => {
                        let mut opts = opts;
                        opts.cells = cells;
                        let mesh = fluidcraft::geometry::TriMesh::new(tris.unwrap().to_vec()).with_solids(&solids);
                        fluidcraft::tunnel::lattice_mesh(mesh, &opts).map(|m| (Arc::new(m) as _, None))
                    }
                    MeshKey::Sea { .. } if fluidcraft_api::fv::overset_sea_plan(&case).is_some() => fluidcraft_api::fv::overset_view(&case).map(|(v, _)| (Arc::new(v) as _, None)),
                    _ if kept.is_some() => fluidcraft_api::mesh::load(file.as_deref(), kept.as_ref().unwrap()).map(|m| (m.mesh.clone() as _, Some(m.hash.clone()))),
                    _ if show == Show::OfRun => {
                        let part_box = fluidcraft_api::mesh::part_box_of(&case);
                        let made = fluidcraft_api::mesh::recipe(&case, &mesh, part_box).map(|r| fluidcraft_api::mesh::recall(&r.inputs().hash()));
                        made.and_then(|m| m.ok_or_else(|| MESH_GONE.into())).map(|m| (m.mesh.clone() as _, None))
                    }
                    // the way runs make it, so the scene shows the cells and surface names the solver
                    // gets; made as a job, which the status bar shows with its Cancel
                    _ => fluidcraft_api::meshjob::obtain(&case, file.as_deref(), true, &mesh, None).map(|(m, _, _)| (m.mesh.clone() as _, Some(m.hash.clone()))),
                });
                let _ = tx.send(r.map(|(m, hash)| (m, t.elapsed().as_secs_f64(), hash)));
                ctx.request_repaint();
            })
            .expect("spawn mesher thread");
        self.mesh_job = Some((name.to_string(), key, rx));
        true
    }

    /// Before any run, field scenes show the solver's mesh with its cells' volume and quality as
    /// fields, once it is generated and up to date (read on a thread of its own); until then they
    /// say to generate it.
    fn mesh_fields_before_run(&mut self) {
        if self.field_views.fields.is_some() || self.running() {
            return;
        }
        let name = self.session.case.solver.mesh.clone();
        let m = self.session.case.meshes.by_name(&name);
        let fv = m.is_some_and(|m| !matches!(m.kind, MeshKind::Lattice { .. }));
        let st = self.mesh_status.get(&name);
        let ready = fv && st.is_some_and(|s| s.generated && s.up_to_date);
        let hash = m.and_then(|m| m.generated.as_ref()).map(|g| g.inputs_hash.clone()).filter(|_| ready);
        let made_by_run = st.is_some_and(|s| s.made_by_run);
        self.field_views.before_run_hint = (fv && !ready && !made_by_run)
            .then(|| format!("Before a run it shows the cells of the mesh \"{name}\" with their volume and quality (to colour by or threshold) once the mesh is generated: right-click it, Generate mesh."));
        self.field_views.mesh_before_run(&self.session.case, self.session.case_path.clone(), hash);
    }

    /// Clear generated mesh: forget the mesh kept with mesh `name` (undo brings it back).
    fn clear_mesh(&mut self, name: &str) {
        if self.running() {
            self.note("Stop the run before clearing the mesh");
            return;
        }
        match self.exec("mesh.clear", serde_json::json!({ "mesh": name })) {
            Ok(r) if r["cleared"] == true => {
                self.meshes.remove(name);
                self.mesh_status.refresh();
                self.mesh_status.show_again();
                self.info(format!("{name}: generated mesh cleared, the next run meshes first{}", crate::undo::hint(&self.session)));
            }
            Ok(_) => self.info(format!("{name} has no generated mesh")),
            Err(e) => self.error(format!("mesh.clear: {e}")),
        }
    }

    /// Check mesh: make or read mesh `name` as a run would on a background thread and check it
    /// (`mesh.check`); the answer fills the Quality section of its panel, which is shown, and
    /// a line of the Output.
    fn check_mesh(&mut self, ctx: &egui::Context, name: &str) {
        if self.running() {
            self.note("Stop the run before checking the mesh");
            return;
        }
        if let Some(n) = self.mesh_checks.running() {
            self.info(format!("wait for the check of {n}"));
            return;
        }
        if !self.can_mesh(name) {
            self.error(format!("{name} cannot be checked yet: import a part first, or wait for the mesh being made"));
            return;
        }
        let key = self.mesh_key(name).map(|k| format!("{k:?}")).unwrap_or_default();
        if self.mesh_checks.start(&self.session.case, self.session.case_path.clone(), name, key, ctx) {
            self.info(format!("checking {name}…"));
            // its panel shows the answer
            self.show_properties(NodeId::obj(Kind::Mesh, name));
        }
    }

    /// The Import mesh window: what the file holds in the unit picked; Import adds it with
    /// `mesh.import`, then shows it.
    fn mesh_import_window(&mut self, ctx: &egui::Context) {
        let Some(d) = self.mesh_import.as_mut() else { return };
        let scale = self.session.case.tunnel.scale;
        let part = self.part.as_ref().and(self.part_size).map(|s| s.map(|v| v * scale));
        match d.show(ctx, &self.session.case, part) {
            crate::meshimport::Outcome::Open => {}
            crate::meshimport::Outcome::Cancel => self.mesh_import = None,
            crate::meshimport::Outcome::Import(params) => {
                self.mesh_import = None;
                match self.exec("mesh.import", params) {
                    Ok(r) => {
                        let name = r["mesh"].as_str().unwrap_or_default().to_string();
                        self.info(format!("imported {name}: {} cells, extents {}", crate::meshstatus::count(r["cells"].as_u64().unwrap_or(0) as usize, false), r["extents"]["text"].as_str().unwrap_or("")));
                        for w in r["warnings"].as_array().into_iter().flatten().filter_map(|w| w.as_str()) {
                            self.error(upper_first(w));
                        }
                        self.selected = NodeId::obj(Kind::Mesh, &name);
                        self.reveal = true;
                        self.generate_mesh(ctx, &name);
                    }
                    Err(e) => self.error(format!("import mesh: {e}")),
                }
            }
        }
    }

    /// The NACA airfoil window: Make adds the 2D mesh with `mesh.airfoil`, then shows it.
    fn airfoil_window(&mut self, ctx: &egui::Context) {
        let Some(d) = self.airfoil.as_mut() else { return };
        match d.show(ctx) {
            crate::meshimport::Outcome::Open => {}
            crate::meshimport::Outcome::Cancel => self.airfoil = None,
            crate::meshimport::Outcome::Import(params) => {
                self.airfoil = None;
                match self.exec("mesh.airfoil", params) {
                    Ok(r) => {
                        let name = r["mesh"].as_str().unwrap_or_default().to_string();
                        let first = fluidcraft_api::automesh::length(r["airfoil"]["first_cell"].as_f64().unwrap_or(0.0));
                        self.info(format!(
                            "made {name}: {} cells, {} layers, first cell {first}",
                            crate::meshstatus::count(r["cells"].as_u64().unwrap_or(0) as usize, false),
                            r["airfoil"]["layers"]
                        ));
                        self.selected = NodeId::obj(Kind::Mesh, &name);
                        self.reveal = true;
                        self.generate_mesh(ctx, &name);
                    }
                    Err(e) => self.error(format!("NACA airfoil: {e}")),
                }
            }
        }
    }

    /// A finished check of a mesh: its summary in the Output.
    fn poll_mesh_check(&mut self) {
        match self.mesh_checks.poll() {
            Some((_, Ok(r))) => {
                self.info(upper_first(r["summary"].as_str().unwrap_or_default()));
                // where the worst cell of each failing quality number is
                for line in r["worst_lines"].as_array().into_iter().flatten().filter_map(|l| l.as_str()) {
                    self.info(format!("  {line}"));
                }
            }
            Some((name, Err(e))) => self.error(format!("{name} could not be checked: {e}")),
            None => {}
        }
    }

    /// Write mesh `name` for ParaView (a `.vtu` file) or, with `foam`, as an OpenFOAM `polyMesh`
    /// folder in a folder you pick (`mesh.export`).
    fn export_mesh(&mut self, name: &str, foam: bool) {
        let dir = self.session.case_path.as_ref().and_then(|p| p.parent()).map(Path::to_path_buf);
        let path = if foam {
            let mut dlg = rfd::FileDialog::new().set_title("Folder to write the polyMesh folder in");
            if let Some(d) = &dir {
                dlg = dlg.set_directory(d);
            }
            dlg.pick_folder().map(|d| d.join("polyMesh"))
        } else {
            let mut dlg = rfd::FileDialog::new().add_filter("ParaView (VTU)", &["vtu"]).set_file_name(format!("{}.vtu", name.replace(['/', '\\', ' '], "_")));
            if let Some(d) = &dir {
                dlg = dlg.set_directory(d);
            }
            dlg.save_file()
        };
        let Some(path) = path else { return };
        match self.exec("mesh.export", serde_json::json!({ "mesh": name, "path": path, "format": if foam { "openfoam" } else { "vtu" } })) {
            Ok(r) => {
                // (a name in OpenFOAM is one word)
                let named: Vec<String> = r["renamed"].as_object().into_iter().flatten().filter_map(|(n, w)| Some(format!("{n} is {} there", w.as_str()?))).collect();
                let named = if named.is_empty() { String::new() } else { format!(". A name in OpenFOAM is one word: {}", named.join(", ")) };
                self.info(format!("wrote {}{named}", path.display()));
            }
            Err(e) => self.error(format!("export mesh: {e}")),
        }
    }

    fn poll_mesh(&mut self) {
        let Some((_, _, rx)) = &self.mesh_job else { return };
        let Ok(r) = rx.try_recv() else { return };
        let (name, key, _) = self.mesh_job.take().unwrap();
        match r {
            Ok((m, secs, hash)) => {
                // kept with the case, unless the settings changed while it was being made or it
                // is kept already
                let kept = self.session.case.meshes.by_name(&name).and_then(|x| x.generated.as_ref()).map(|g| g.inputs_hash.clone());
                if hash.is_some_and(|h| kept.as_ref() != Some(&h) && self.mesh_key(&name).as_ref() == Some(&key)) {
                    match self.exec("mesh.make", serde_json::json!({ "mesh": name })) {
                        Ok(_) => {
                            let bad = self.session.case.meshes.by_name(&name).map_or(0, |m| m.to_look_at().len());
                            if bad > 0 {
                                self.info(format!("{name}: {bad} quality check{} to look at (see the mesh's properties)", if bad == 1 { "" } else { "s" }));
                            }
                        }
                        Err(e) => self.error(format!("{name} was made but not kept with the case: {e}")),
                    }
                    self.mesh_status.refresh();
                }
                let part = match (key.part_scale(), &self.part_tris) {
                    (Some(s), Some(t)) => t.iter().map(|tri| tri.map(|p| p.map(|v| (v * s) as f32))).collect(),
                    _ => vec![],
                };
                let total: usize = m.counts().iter().sum();
                self.info(format!("{name} ready: {:.3} M cells in {secs:.1} s", total as f64 / 1e6));
                self.meshes.insert(name, (key, m, Arc::new(part)));
            }
            Err(e) if e == fluidcraft_api::meshjob::CANCELLED => self.info(format!("{name}: meshing was cancelled, nothing was kept")),
            // (the scene goes on without it, and offers to make it)
            Err(e) if e == MESH_GONE => self.mesh_gone = Some((name, key)),
            Err(e) => self.error(format!("meshing failed: {e}")),
        }
    }

    /// A mesh scene: `mesh` and the meshes in `also`, drawn over each other, with a bar to pick
    /// which of the case's meshes the scene shows and to generate the ones not made yet.
    fn mesh_view(&mut self, ui: &mut egui::Ui, scene: &str, mesh: &str, also: &[String]) {
        let all: Vec<String> = self.session.case.meshes.iter().map(|m| m.name.clone()).collect();
        let mut names: Vec<String> = Vec::new();
        for n in std::iter::once(mesh).chain(also.iter().map(|s| s.as_str())) {
            if all.iter().any(|a| a == n) && !names.iter().any(|x| x == n) {
                names.push(n.to_string());
            }
        }
        if names.is_empty() {
            ui.centered_and_justified(|ui| ui.weak(format!("Mesh \"{mesh}\" is not in the case any more. Pick a mesh in the scene's properties.")));
            return;
        }
        // which meshes the scene shows
        let mut pick: Option<Vec<String>> = None;
        if all.len() > 1 {
            ui.horizontal_wrapped(|ui| {
                ui.label("Meshes in this scene").on_hover_text("Show several meshes in one scene, e.g. the LBM lattice with a finite-volume mesh over it. Each gets a row in the legend below to show or hide it and to draw it filled or as edges only.");
                for m in &all {
                    let mut on = names.contains(m);
                    let what = self.session.case.meshes.by_name(m).map(|x| x.kind.describe()).unwrap_or("");
                    if ui.checkbox(&mut on, m).on_hover_text(what).changed() {
                        let mut v = names.clone();
                        if on {
                            v.push(m.clone());
                        } else if v.len() > 1 {
                            v.retain(|x| x != m);
                        }
                        pick = Some(v);
                    }
                }
                if names.len() < all.len() && ui.small_button("All").on_hover_text("Show every mesh of the case here").clicked() {
                    let mut v = names.clone();
                    v.extend(all.iter().filter(|m| !names.contains(m)).cloned());
                    pick = Some(v);
                }
            });
        }
        // each mesh: shown, out of date, being made, or not made yet
        let hl = selection::highlighted(&self.selected, &self.selection, &self.session.case);
        let mut go: Option<String> = None;
        let mut layers = Vec::new();
        let mut waiting: Vec<(String, bool, bool)> = Vec::new();
        // the mesh a run made of the settings as they are now shows by itself, also in the place of
        // an older one
        let of_run = |n: &str, key: &MeshKey| self.mesh_status.get(n).is_some_and(|s| s.in_memory.is_some()) && self.mesh_gone.as_ref().is_none_or(|(m, k)| m != n || k != key);
        let mut fetch: Option<String> = None;
        for n in &names {
            let Some(key) = self.mesh_key(n) else { continue };
            let meshing = self.mesh_job.as_ref().is_some_and(|j| j.0 == *n);
            match self.meshes.get(n) {
                Some((k, m, part)) => {
                    if *k != key && of_run(n, &key) {
                        fetch = Some(n.clone());
                    } else if *k != key {
                        ui.horizontal(|ui| {
                            ui.colored_label(crate::preflight::warning_text(ui), format!("The settings of {n} have changed since it was generated."));
                            if ui.add_enabled(self.can_mesh(n), egui::Button::new(format!("Regenerate {n}"))).clicked() {
                                go = Some(n.clone());
                            }
                        });
                    }
                    layers.push((n.clone(), m.clone(), part.clone()));
                }
                None => {
                    fetch = fetch.or_else(|| of_run(n, &key).then(|| n.clone()));
                    waiting.push((n.clone(), meshing, matches!(key, MeshKey::File { .. })));
                }
            }
        }
        // a generated mesh that is up to date shows as it is, read from memory or its file (once:
        // one that cannot be read is not tried again)
        if self.mesh_job.is_none() {
            let hash = |n: &str| self.session.case.meshes.by_name(n).and_then(|m| m.generated.as_ref()).map(|g| g.inputs_hash.clone()).unwrap_or_default();
            let kept = waiting.iter().find(|(n, _, _)| self.mesh_status.get(n).is_some_and(|s| s.generated && s.up_to_date) && self.mesh_status.try_show(&hash(n))).map(|w| w.0.clone());
            if let Some((n, show)) = kept.map(|n| (n, Show::Kept)).or(fetch.map(|n| (n, Show::OfRun))) {
                if self.start_mesh_job(ui.ctx(), &n, show) {
                    for w in waiting.iter_mut().filter(|w| w.0 == n) {
                        w.1 = true;
                    }
                }
            }
        }
        if !layers.is_empty() {
            for (n, meshing, from_file) in &waiting {
                ui.horizontal(|ui| {
                    if *meshing {
                        ui.spinner();
                        match fluidcraft_api::meshjob::running(n) {
                            Some(j) => ui.weak(j.text()),
                            None => ui.weak(format!("generating {n}…")),
                        };
                    } else {
                        ui.weak(format!("{n} is not made yet."));
                        if ui.add_enabled(self.can_mesh(n), egui::Button::new(if *from_file { format!("Read {n}") } else { format!("Generate {n}") })).clicked() {
                            go = Some(n.clone());
                        }
                    }
                });
            }
            // the picked wake refinement or refinement zone of a mesh shown here
            let preview = self.picked_preview().filter(|(m, _)| names.contains(m)).map(|(_, p)| p);
            let view = self.mesh_scenes.entry(scene.to_string()).or_insert_with(MeshScene::empty);
            view.set_layers(layers);
            view.set_highlight(hl);
            view.set_preview(preview);
            view.ui(ui);
        } else if waiting.iter().any(|w| w.1) {
            ui.centered_and_justified(|ui| ui.spinner());
        } else {
            let can = names.iter().any(|n| self.can_mesh(n));
            let from_file = waiting.first().is_some_and(|w| w.2);
            ui.vertical_centered(|ui| {
                ui.add_space(ui.available_height() * 0.4);
                if self.running() {
                    ui.weak("Stop the run before generating another mesh.");
                } else if !can {
                    ui.weak(if self.part.is_none() && !from_file { "Import a part first." } else { "Wait for the mesh being made." });
                } else {
                    ui.weak(if from_file { "The mesh is read from its file." } else { "The mesh is built from the part and the mesh settings." });
                    if ui.button(if from_file { "Read mesh" } else { "Generate mesh" }).clicked() {
                        go = names.iter().find(|n| self.can_mesh(n)).cloned();
                    }
                }
            });
        }
        if let Some(v) = pick {
            if let Some(i) = self.session.case.scenes.find(scene) {
                if let Some(s) = self.session.case.scenes.get_mut(i) {
                    s.kind = SceneKind::Mesh { mesh: v[0].clone(), also: v[1..].to_vec() };
                }
            }
        }
        if let Some(n) = go {
            self.generate_mesh(ui.ctx(), &n);
        }
    }

    fn running(&self) -> bool {
        self.run.as_ref().is_some_and(|r| r.finished.is_none())
    }

    fn start(&mut self, _ctx: &egui::Context) {
        let issues = self.session.case.check();
        for i in &issues {
            if i.error {
                self.error(format!("cannot run: {}", i.message));
            } else {
                self.info(format!("warning: {}", i.message));
            }
        }
        if issues.iter().any(|i| i.error) {
            return;
        }
        // through the command layer, as an agent starts a run: journaled
        if let Err(e) = self.exec("run.start", serde_json::json!({})) {
            self.error(format!("cannot run: {e}"));
            return;
        }
        self.begin_run();
    }

    /// Where a run goes on from: `r` is what run.resume answers.
    fn continuing(&self, r: &serde_json::Value) -> String {
        let at = match self.session.case.solver.method.run_kind() {
            RunKind::Steady => format!("iteration {}", r["step"]),
            _ => format!("step {} (t = {} s)", r["step"], r["time"]),
        };
        format!("continuing from {at} of {}", r["continues_from"].as_str().unwrap_or(""))
    }

    /// Continue from the restart file that `from` names, for `steps` more steps, or until the stopping
    /// criteria say so: when one of them has said so already, the question is what next.
    fn resume(&mut self, from: crate::solution::Kept, steps: Option<usize>) {
        use crate::solution::Kept;
        let mut asked = match &from {
            Kept::InMemory => serde_json::json!({}),
            Kept::OfRun(run) => serde_json::json!({ "run": run }),
            Kept::InFile(file) => serde_json::json!({ "file": file }),
        };
        if let Some(n) = steps {
            asked["steps"] = n.into();
        }
        match self.exec("run.resume", asked) {
            Ok(r) => {
                self.info(self.continuing(&r));
                for d in r["damaged_restart_files"].as_array().into_iter().flatten().filter_map(|d| d.as_str()) {
                    self.error(format!("a newer restart file is damaged and was not used: {d}"));
                }
                self.begin_run();
            }
            Err(e) => match fluidcraft_api::run::met_in(&e).zip(self.left_off(from)) {
                Some((why, st)) => self.solution.ask_next(why, st),
                None => self.error(format!("cannot continue: {e}")),
            },
        }
    }

    /// Where the run left off whose restart file `kept` names.
    fn left_off(&self, kept: crate::solution::Kept) -> Option<crate::solution::State> {
        use crate::solution::Kept;
        let (run, step) = match &kept {
            Kept::InMemory => return Some(self.solution_state(None)),
            Kept::OfRun(run) => (*run, self.session.latest_restart(Some(*run)).ok()?.1.step),
            // (<run>/restart/<file>)
            Kept::InFile(file) => {
                let run = file.parent()?.parent()?.file_name()?.to_str()?.parse().ok()?;
                (run, fluidcraft_case::restart::open(file).ok()?.0.step)
            }
        };
        Some(crate::solution::State { live: false, outdated: None, step: step as usize, run: run.into(), kept, ..self.solution_state(None) })
    }

    /// The run a case opened again can go on from: its newest, which the box above the tree shows, where
    /// the case is as it was run and the run saved a restart file. With the step of that file.
    fn kept_solution(&self) -> Option<(u32, u64)> {
        let shown = self.stored.get().filter(|_| self.session.run.is_none() && self.answers.since.is_none())?;
        self.restart_hint.1.filter(|(run, _)| *run == shown.manifest.run && !self.session.refined_lattice())
    }

    /// After a saved state is closed: the run's own fields (its live or last ones), else the
    /// latest saved fields of the case's runs.
    fn show_own_fields(&mut self) {
        self.field_views.clear();
        if self.running() {
            // the next live snapshot comes within moments
            return;
        }
        match self.session.run.as_ref().map(|r| r.fields()) {
            Some(Ok(f)) => self.field_views.set_fields(f),
            _ => self.field_views.load_saved(self.session.output_dir(), self.session.runs_newest_first()),
        }
    }

    /// The time bar over a scene: step, play and pause through the run's saved states. Every
    /// field scene follows, as the state shown is the session's opened state.
    fn time_bar(&mut self, ui: &mut egui::Ui) {
        let asked = self.timebar.ui(ui, &mut self.session);
        self.states_asked(asked);
    }

    /// What the time bar or the track read or closed.
    fn states_asked(&mut self, asked: crate::states::Asked) {
        for (err, line) in asked.log {
            if err {
                self.error(line);
            } else {
                self.info(line);
            }
        }
        if let Some(f) = asked.opened {
            self.field_views.set_fields(f);
        }
        if asked.closed {
            self.show_own_fields();
        }
    }

    /// Show the session's latest run (started here or by an agent).
    fn begin_run(&mut self) {
        self.notices.run_began(self.log.len());
        self.field_views.clear();
        self.slice_xy = None;
        self.slice_xz = None;
        self.run = Some(Run {
            id: self.session.run_id,
            summary: "setting up the grid and wall distances…".into(),
            device: String::new(),
            total: None,
            samples: vec![],
            history_cleared: false,
            pre_samples: vec![],
            residuals: vec![],
            in_precursor: false,
            ctx: None,
            meshing: None,
            mlups: 0.0,
            status: None,
            finished: None,
            started: std::time::Instant::now(),
            first_step: 0,
            met: vec![],
            table: Default::default(),
            fix: None,
            sent: Sent::of(&self.session.case),
        });
        // the picture or plot in front stays there; from the geometry or the mesh a picture opens
        if self.tabs.get(self.active).is_some_and(|n| n.shows_a_run(&self.session.case)) {
            return;
        }
        if let Some(sc) = fluidcraft_api::scenes::live_scene(&self.session.case, self.session.part.as_ref().map(|p| p.size)) {
            let n = NodeId::obj(Kind::Scene, &sc.name);
            self.open_tab(n);
        }
    }

    /// Send the run what it takes of its case when that has changed. One that has ended gives the
    /// reports made or changed since their values, from the solution it keeps.
    fn sync_run(&mut self, ctx: &egui::Context) {
        // wait until a typed number is finished, so "450" is not sent as "4" first, and until one
        // that is dragged is let go
        if ctx.egui_wants_keyboard_input() || ctx.input(|i| i.pointer.any_down()) {
            return;
        }
        let Some(r) = self.run.as_mut().filter(|r| !r.sent.is_of(&self.session.case)) else { return };
        r.sent = Sent::of(&self.session.case);
        self.session.push_criteria();
    }

    fn poll(&mut self, ctx: &egui::Context) {
        self.poll_mesh();
        self.poll_mesh_check();
        self.notices.watch_jobs(ctx);
        self.mesh_status.update(&self.session.case, self.session.case_path.as_deref(), ctx);
        self.field_views.poll();
        self.stored.poll(&self.session, ctx);
        self.answers.update(&self.session, self.stored.get(), ctx);
        let mut msgs = vec![];
        while let Ok(m) = self.run_rx.try_recv() {
            msgs.push(m);
        }
        for (id, m) in msgs {
            // an older run's last events, or a run cleared since
            if id != self.session.run_id || self.session.run.is_none() {
                continue;
            }
            if self.run.as_ref().is_none_or(|r| r.id != id) {
                // a run an agent started
                self.begin_run();
            }
            let run = self.run.as_mut().unwrap();
            match m {
                FromWorker::Meshing(job) => run.meshing = Some(job),
                FromWorker::Ready { summary, device, total, ctx, precursor, from } => {
                    if run.meshing.take().is_some() {
                        // the mesh is in memory now: the tree gives its cells, a mesh scene shows it
                        self.mesh_status.refresh();
                        self.mesh_gone = None;
                    }
                    if run.in_precursor && !precursor {
                        // full case starts: the initialisation ends at t = 0
                        let t_end = run.pre_samples.last().map_or(0.0, |s| s.time);
                        for s in &mut run.pre_samples {
                            s.time -= t_end;
                        }
                        run.summary = format!("{}\n{summary}", run.summary);
                    } else {
                        run.summary = summary;
                    }
                    run.in_precursor = precursor;
                    run.mlups = 0.0;
                    run.status = None;
                    run.device = device;
                    run.total = total;
                    run.ctx = Some(ctx);
                    run.first_step = from;
                    run.started = std::time::Instant::now();
                }
                FromWorker::Limit(total) => run.total = total,
                // the advisor reads where the Courant number was largest from the session's run, and the
                // answer whether its flow is wrong
                FromWorker::CourantSpot(_) | FromWorker::EnergySpot(_) => {}
                // the study of the wind comfort reads it from the runs of its own
                FromWorker::Wind(_) => {}
                FromWorker::Met(m) => run.met = m,
                FromWorker::HistoryCleared => {
                    run.history_cleared = true;
                    run.samples.clear();
                    run.pre_samples.clear();
                    run.residuals.clear();
                }
                FromWorker::Continued { total } => {
                    let what = crate::solution::step_word(match run.status {
                        Some(s) if s.steady() => RunKind::Steady,
                        Some(_) => RunKind::Transient,
                        None => RunKind::Lattice,
                    });
                    self.going_on(total);
                    let from = self.run.as_ref().map_or(0, |r| r.first_step);
                    self.info(format!("run {} goes on from {what} {from}", self.session.run_number()));
                }
                FromWorker::Residuals(row) => {
                    if !run.in_precursor {
                        // the table prints them as the case's residual plot shows them
                        let steady = run.status.is_none_or(|s| s.steady());
                        let rows = run.table.rows(steady, row.step, row.time, &row.read());
                        run.residuals.push(row);
                        for r in rows {
                            self.info(r);
                        }
                    }
                }
                FromWorker::Sample { sample, mlups, status } => {
                    if run.in_precursor {
                        run.pre_samples.push(*sample);
                    } else {
                        run.samples.push(*sample);
                    }
                    // already averaged over the last seconds of the run
                    run.mlups = mlups;
                    run.status = status;
                }
                FromWorker::Reports(changed) => fluidcraft_api::run::take_reports(&mut run.samples, changed),
                FromWorker::Earlier(e) => (run.samples, run.residuals) = (e.samples.clone(), e.residuals.clone()),
                FromWorker::Steps { mlups, .. } => run.mlups = mlups,
                // the time step the run picked: the physics' automatic time step shows it
                FromWorker::TimeStep(_) => {
                    // the automatic time step follows the run: not a field's edit
                    self.session.adopt_run_values();
                    self.edits.rebase(&self.session.case);
                }
                FromWorker::Slice { xy, xz } => {
                    let to_tex = |im: fluidcraft::output::Image| egui::ColorImage::from_rgb([im.w, im.h], &im.rgb);
                    let opt = TextureOptions::NEAREST;
                    if let Some(xy) = xy {
                        match &mut self.slice_xy {
                            Some(t) => t.set(to_tex(xy), opt),
                            None => self.slice_xy = Some(ctx.load_texture("slice_xy", to_tex(xy), opt)),
                        }
                    }
                    if let Some(xz) = xz {
                        match &mut self.slice_xz {
                            Some(t) => t.set(to_tex(xz), opt),
                            None => self.slice_xz = Some(ctx.load_texture("slice_xz", to_tex(xz), opt)),
                        }
                    }
                }
                FromWorker::Finished { stopped, reason } => {
                    let m = if stopped { "run stopped".to_string() } else { format!("run finished: {reason}") };
                    if !stopped {
                        // what it found, and why it ended there
                        let found = fluidcraft_api::report_table::run_answer(&self.session).map(|a| format!("{}\n{}\n", a.line(), a.in_words)).unwrap_or_default();
                        let why =
                            if self.session.case.stopping.by_name(&reason).is_some() { format!("Ended by its stopping criterion \"{reason}\".") } else { upper_first(&reason) };
                        self.notices.run_ended(ctx, false, &format!("{found}{why}"));
                    }
                    run.meshing = None;
                    if run.ctx.is_none() {
                        // stopped before its first step: scenes and plots say so, not what it was at
                        run.summary = format!("The run was {reason}: it has no results.");
                    }
                    run.finished = Some((stopped, reason));
                    self.info(m);
                }
                FromWorker::Note(n) => self.info(n),
                FromWorker::Exported(Ok(p)) => self.info(format!("wrote {}", p.display())),
                FromWorker::Exported(Err(e)) => self.error(format!("export failed: {e}")),
                // live snapshots of every zone and field, for the field scenes
                // (not over a saved state opened to look at: File > Saved states… closes it)
                FromWorker::Fields(f) if self.session.opened.is_none() => self.field_views.set_fields(f),
                FromWorker::Fields(_) => {}
                FromWorker::Fix(f) => run.fix = Some(f),
                FromWorker::Error(e) => {
                    run.meshing = None;
                    run.finished = Some((true, "error".into()));
                    run.summary = format!("could not start: {e}");
                    // a diverged steady run: open Solver > Numerics at the row the hint names
                    if let Some(value) = crate::solution::named_value(&e) {
                        self.solution.show_numerics = Some(value);
                        self.show_properties(NodeId::Solver);
                    }
                    self.notices.run_ended(ctx, true, &e);
                    self.error(e);
                }
            }
        }
    }

    /// Ask where to save, write the HTML report of the case and its run (the `report.html`
    /// command with `params`, as an agent would), and open it in the browser.
    fn create_report(&mut self, mut params: serde_json::Value) {
        let c = &self.session.case;
        let name = c.tunnel.stl.file_stem().map(|s| format!("{}-report.html", s.to_string_lossy())).unwrap_or_else(|| "report.html".into());
        let mut dlg = rfd::FileDialog::new().add_filter("HTML report", &["html"]).set_file_name(name);
        if let Some(d) = self.session.case_path.as_ref().and_then(|p| p.parent()) {
            dlg = dlg.set_directory(d);
        }
        let Some(path) = dlg.save_file() else { return };
        params["path"] = serde_json::json!(path);
        match fluidcraft_api::execute(&mut self.session, "report.html", params) {
            Ok(r) => {
                self.info(format!("wrote {}", path.display()));
                for n in r.json["scene_notes"].as_array().into_iter().flatten().filter_map(|n| n.as_str()) {
                    self.info(format!("report: {n}"));
                }
                open_in_browser(&path);
            }
            Err(e) => self.error(format!("report: {}", e.message)),
        }
    }

    /// Ask where to save, then write the settings summary (the `report.summary` command, as an
    /// agent would): Markdown, or JSON when the file ends in .json.
    fn export_summary(&mut self) {
        let stem = self.session.case_path.as_ref().and_then(|p| p.file_name()).map(|n| n.to_string_lossy().replace(".fluidcraft.toml", "")).unwrap_or_else(|| "case".into());
        let mut dlg = rfd::FileDialog::new().add_filter("Markdown", &["md"]).add_filter("JSON", &["json"]).set_file_name(format!("{stem}-settings.md"));
        if let Some(d) = self.session.case_path.as_ref().and_then(|p| p.parent()) {
            dlg = dlg.set_directory(d);
        }
        let Some(path) = dlg.save_file() else { return };
        let format = if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("json")) { "json" } else { "md" };
        match self.exec("report.summary", serde_json::json!({ "path": path, "format": format })) {
            Ok(_) => self.info(format!("wrote {}", path.display())),
            Err(e) => self.error(format!("settings summary: {e}")),
        }
    }

    fn menu(&mut self, ui: &mut egui::Ui) -> Option<crate::solution::State> {
        crate::theme::header(ui);
        let mut solution = None;
        egui::MenuBar::new().ui(ui, |ui| {
            ui.set_min_height(24.0);
            ui.image((self.app_icon.id(), egui::vec2(21.0, 21.0)));
            ui.label(RichText::new("FluidCraft").strong());
            ui.separator();
            ui.menu_button("File", |ui| {
                if ui.add(egui::Button::new("New case…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::NewCase))).on_hover_text("Start a case from a template, or an empty one").clicked() {
                    self.ask(Pending::NewCase(Some(0)));
                }
                if ui.add(egui::Button::new("Open case…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::OpenCase))).clicked() {
                    self.ask(Pending::Open(None));
                }
                if ui.button("Import settings from a case…").on_hover_text("Bring physics, materials, boundaries, mesh settings, solver, stopping criteria, reports, plots, scenes and derived parts from another case file, matched by name").clicked() {
                    self.import_settings.start(None);
                    ui.close();
                }
                ui.menu_button("Open recent", |ui| {
                    if self.recent.is_empty() {
                        ui.weak("Cases you open or save show up here.");
                    }
                    for e in self.recent.entries() {
                        let (name, _) = crate::recent::split(&e.path);
                        let label = if e.pinned { format!("{name}  (pinned)") } else { name };
                        let r = ui.add_enabled(e.there, egui::Button::new(label)).on_hover_text(e.hover()).on_disabled_hover_text(e.hover());
                        if r.clicked() {
                            self.ask(Pending::Open(Some(e.path.clone())));
                        }
                        r.context_menu(|ui| {
                            if ui.button(if e.pinned { "Unpin" } else { "Pin to the top" }).clicked() {
                                self.recent.set_pinned(&e.path, !e.pinned);
                                ui.close();
                            }
                        });
                    }
                });
                if ui.button("Start page").on_hover_text("Templates, recent cases and recovered work").clicked() {
                    self.show_start_page();
                }
                ui.separator();
                if ui.add_enabled(!self.running(), egui::Button::new("Import part…")).on_hover_text("Read STL, 3MF or STEP files as the case's parts, a unit each").on_disabled_hover_text(crate::nodeactions::LOCKED).clicked() {
                    self.import_dialog();
                }
                ui.separator();
                if ui.add(egui::Button::new("Save case").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::Save))).clicked() {
                    self.save();
                }
                if ui.add(egui::Button::new("Save case as…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::SaveAs))).on_hover_text("Save the case to another file and go on working on that file").clicked() {
                    self.save_as(false);
                }
                if ui.button("Save a copy…").on_hover_text("Write a copy of the case to another file and go on working on this one").clicked() {
                    self.save_as(true);
                }
                if ui.button("Versions…").on_hover_text("Keep the case under a name, compare and go back to it").clicked() {
                    self.versions.open = true;
                }
                if ui.button("Compare with a case…").on_hover_text("List what differs between this case and another case file, and take its values one by one").clicked() {
                    self.compare.choose();
                }
                if ui.button("Saved states…").on_hover_text("Open a moment a run saved, also while it runs, from this case or any folder (another case, the KCS program's output); continue from a restart file").clicked() {
                    self.states.show_folder(None);
                }
                ui.separator();
                let can_export = self.run.as_ref().is_some_and(|r| !r.samples.is_empty());
                let fields = self.export.available(&self.session);
                let b = ui.add_enabled(fields, egui::Button::new("Export flow field…"));
                let b = b.on_hover_text("The flow field for ParaView, of the run in memory or any saved state, also every saved step as a time series").on_disabled_hover_text("Nothing to export yet: run the case first");
                if b.clicked() {
                    self.export.open_current(&self.session);
                }
                let latest = self.session.newest_run().map(|r| r.0);
                let r = ui.add_enabled(can_export || latest.is_some(), egui::Button::new("Export flow field (EnSight)…"));
                if r.on_hover_text("EnSight Gold case: the live run's fields now, or every saved state of the latest stored run as a time set").clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("EnSight case", &["case"]).set_file_name("flow.case").save_file() {
                        // through the command layer, as an agent would (export.ensight)
                        let params = match (&self.session.run, latest) {
                            (Some(_), _) | (None, None) => serde_json::json!({ "path": p }),
                            (None, Some(run)) => serde_json::json!({ "path": p, "run": run }),
                        };
                        match self.exec("export.ensight", params) {
                            Ok(v) => self.info(format!("wrote {} ({} {})", p.display(), v["states"], if v["states"] == 1 { "state" } else { "states" })),
                            Err(e) => self.error(format!("export EnSight: {e}")),
                        }
                    }
                }
                // the reports' history of the run shown: in a case opened again, its newest stored run
                let stored = self.stored.get().filter(|st| self.session.run.is_none() && !st.samples.is_empty()).map(|st| st.manifest.run);
                let r = ui.add_enabled(can_export || stored.is_some(), egui::Button::new("Export reports (CSV)…"));
                let what = match stored {
                    Some(n) => format!("The history of every report and of the force along X, Y and Z in stored run {n}, one row per sample, units in the headings"),
                    None => "The history of every report and of the force along X, Y and Z, one row per sample, units in the headings".to_string(),
                };
                if r.on_hover_text(what).clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("CSV", &["csv"]).set_file_name("reports.csv").save_file() {
                        // through the command layer, as an agent would (export.forces)
                        match self.exec("export.forces", serde_json::json!({ "path": p })) {
                            Ok(_) => self.info(format!("wrote {}", p.display())),
                            Err(e) => self.error(format!("export reports: {e}")),
                        }
                    }
                }
                // a case opened again reports on its newest stored run
                let has_run = self.session.run.is_some() || self.stored.get().is_some();
                let r = ui.button("Create HTML report…").on_hover_text(if has_run {
                    "Results, settings with their source, plots, scenes and a QA stamp on one page"
                } else {
                    "No run yet: the report shows the set-up and the checks only"
                });
                if r.clicked() {
                    self.report_window.open_for(&self.session);
                }
                if ui.button("Export settings summary…").on_hover_text("Every setting and where it came from, as Markdown or JSON text that diffs well in git and pastes into an e-mail").clicked() {
                    self.export_summary();
                }
                ui.separator();
                if ui.add(egui::Button::new("Settings…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::Settings))).on_hover_text("Theme, mouse, layout, units and keys: every preference of Studio in one place").clicked() {
                    self.settings.open_at(settings::Page::Appearance);
                }
                if ui.button("Quit").clicked() {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
                }
            });
            ui.menu_button("Edit", |ui| {
                let running = self.running();
                for redo in [false, true] {
                    let (word, key) = if redo { ("Redo", crate::keys::text(ui.ctx(), crate::keys::Do::Redo)) } else { ("Undo", crate::keys::text(ui.ctx(), crate::keys::Do::Undo)) };
                    let label = self.session.history.label(redo, &self.session.case);
                    let waits = running && label.is_some() && !self.session.undo_is_live(redo);
                    let text = label.as_deref().map_or_else(|| word.to_string(), |l| format!("{word}: {}", crate::undo::short(l)));
                    let b = ui.add_enabled(label.is_some() && !waits, egui::Button::new(text).shortcut_text(key));
                    let b = match &label {
                        Some(l) if waits => b.on_disabled_hover_text(format!(
                            "{word} {l}: waits until the run stops (while a run goes, only steps on stopping criteria, reports, plots, scenes, derived parts, field functions, the numerics and the Step count)"
                        )),
                        Some(l) => b.on_hover_text(l),
                        None => b.on_disabled_hover_text(format!("Nothing to {}", word.to_lowercase())),
                    };
                    if b.clicked() {
                        self.undo(redo);
                    }
                }
                if ui.button("History…").on_hover_text("The steps Undo and Redo go through, to go back to any of them; the journal of commands, to save as a macro").clicked() {
                    self.history.open = true;
                }
                ui.separator();
                self.edit_menu_entries(ui);
                ui.separator();
                if ui.add(egui::Button::new("Find in the tree").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::Find))).on_hover_text("Filter the tree by words, problems or what you changed").clicked() {
                    self.show_browser();
                    self.tree_filter.find();
                }
                if ui.add(egui::Button::new("Search…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::Search))).on_hover_text("Find any action, tree node or word").clicked() {
                    self.palette.toggle();
                }
            });
            ui.menu_button("Mesh", |ui| self.mesh_menu(ui));
            ui.menu_button("Solution", |ui| self.solution_menu(ui));
            ui.menu_button("View", |ui| {
                ui.menu_button("Theme", |ui| {
                    for c in crate::theme::Choice::ALL {
                        if ui.radio(self.prefs.theme == c, c.label()).clicked() {
                            self.prefs.theme = c;
                            crate::theme::apply(ui.ctx(), c);
                        }
                    }
                });
                ui.checkbox(&mut self.prefs.description, "Description").on_hover_text("Show help for the selected property. When space is limited, open Description in the panel header.");
                ui.separator();
                let views: Vec<NodeId> = self
                    .session
                    .case
                    .scenes
                    .iter()
                    .map(|s| NodeId::obj(Kind::Scene, &s.name))
                    .chain(self.session.case.monitors.iter().map(|m| NodeId::obj(Kind::Monitor, &m.name)))
                    .chain([NodeId::ReportValues, NodeId::Runs, NodeId::Study])
                    .collect();
                for n in views {
                    if ui.button(n.label()).clicked() {
                        self.open_tab(n);
                    }
                }
                ui.separator();
                ui.menu_button("Workspace", |ui| self.workspace_options(ui));
                self.layout_menu(ui);
                ui.separator();
                self.history_menu(ui);
            });
            ui.menu_button("Tools", |ui| {
                if ui.button("Parameter study…").on_hover_text("Try several speeds, angles, sizes, files or anything else the case has: a run for each, and what they gave side by side").clicked() {
                    self.open_tab(NodeId::Study);
                }
                if ui.button("Wind comfort…").on_hover_text("How often it blows too hard for people on foot round the buildings: the wind from every direction, by NEN 8100 or Lawson").clicked() {
                    self.wind_comfort.open = true;
                }
                if ui.button("Jobs…").on_hover_text("Runs that go on in the background, also when Studio is closed").clicked() {
                    self.jobs.open = true;
                }
                if ui.button("Best practice…").on_hover_text("Check the whole case against published CFD guidelines, on the way to a valid simulation").clicked() {
                    self.advisor.open = true;
                }
                self.macro_menu(ui);
                if ui.button("Export animation…").on_hover_text("The saved states of a run drawn as numbered PNG pictures and, when ffmpeg is installed, an MP4").clicked() {
                    let scene = match &self.selected {
                        NodeId::Obj(Kind::Scene, n) => Some(n.clone()),
                        _ => None,
                    };
                    self.animation.open_for(scene.as_deref());
                }
                if ui.button("Render in Blender…").on_hover_text("A photo-realistic picture or video of a scene, rendered by Blender").clicked() {
                    self.blender.open = true;
                }
                if ui.button("Render test").on_hover_text("A made-up scene that shows what the 3D view draws, and how fast: to check the graphics card").clicked() {
                    self.open_tab(NodeId::RenderTest);
                }
                if ui.button("Field functions…").on_hover_text("Fields made from others by an expression, such as mag($Velocity) / 10, to colour scenes by").clicked() {
                    self.field_functions.open = true;
                }
                ui.separator();
                if ui.add(egui::Button::new("Settings…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::Settings))).on_hover_text("Theme, mouse, layout, units and keys: every preference of Studio in one place").clicked() {
                    self.settings.open_at(settings::Page::Appearance);
                }
            });
            ui.menu_button("Help", |ui| {
                if ui.add(egui::Button::new("Search…").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::Search))).clicked() {
                    self.palette.toggle();
                }
                if ui.button("Glossary").on_hover_text("Every FluidCraft word explained, with the STAR-CCM+ and Fluent names").clicked() {
                    self.glossary.open = true;
                }
                if ui.add(egui::Button::new("What is this?").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::WhatIsThis))).on_hover_text("The glossary at the node selected in the tree; F1 over a field's name, or in a field, explains that field").clicked() {
                    let ctx = ui.ctx().clone();
                    self.what_is_this(&ctx, false);
                }
                if ui.button("User guide").on_hover_text("The whole user guide, inside Studio").clicked() {
                    self.guide.open_at("");
                }
                if ui.button("Keyboard shortcuts").on_hover_text("Every key of Studio, where it works and what it does").clicked() {
                    self.keys_window.open = true;
                }
                ui.separator();
                if ui.button("Getting started").on_hover_text("The first steps in the user guide: import a part, set the speed, press Run").clicked() {
                    self.guide.open_at("fluidcraft-studio-desktop-app");
                }
                ui.menu_button("Tutorials", |ui| {
                    for (k, t) in crate::help::TUTORIALS.iter().enumerate() {
                        if ui.button(format!("{k}. {}", t.title())).on_hover_text("A lesson that does one case from the start, step by step; opens inside Studio").clicked() {
                            self.guide.open_tutorial(k);
                        }
                    }
                });
                if ui.button("Website (fluidcraft.io)").on_hover_text("Tutorials, downloads and news").clicked() {
                    ui.ctx().open_url(egui::OpenUrl::new_tab("https://fluidcraft.io"));
                }
                if ui.button("Ask a question (GitHub Discussions)").on_hover_text("Ask the community and the developers; opens GitHub in your browser").clicked() {
                    ui.ctx().open_url(egui::OpenUrl::new_tab("https://github.com/Assistance-Systems/Fluidcraft/discussions"));
                }
                if ui.button("Report a problem…").on_hover_text("Build a bug report you can read, copy or open as a GitHub issue; nothing is sent by itself").clicked() {
                    self.bug_report.open_new();
                }
                if ui.button("About FluidCraft…").clicked() {
                    self.about_open = true;
                }
            });
            if !self.start_page {
                let st = self.solution_state(self.run_blocker());
                self.quick_buttons(ui, &st);
                solution = Some(st);
            }
        });
        solution
    }

    /// The mesh the Mesh menu and the search act on: the one selected in the tree, else the
    /// solver's.
    fn mesh_target(&self) -> String {
        match &self.selected {
            NodeId::Obj(Kind::Mesh, n) if self.session.case.meshes.find(n).is_some() => n.clone(),
            _ => self.session.case.solver.mesh.clone(),
        }
    }

    /// The Mesh menu: what a mesh's right-click offers, for the mesh selected in the tree, else
    /// the solver's.
    fn mesh_menu(&mut self, ui: &mut egui::Ui) {
        let name = self.mesh_target();
        let Some(m) = self.session.case.meshes.by_name(&name).cloned() else {
            ui.weak("The case has no mesh.");
            return;
        };
        ui.weak(format!("{name} ({})", m.kind.describe()));
        let mut out = vec![];
        // the mesh's own entries of its right-click (Check mesh, New refinement zone, …), then
        // what is made of it
        let node = NodeId::obj(Kind::Mesh, &name);
        let st = crate::nodeactions::state(self.running(), self.part.is_some());
        let own: Vec<_> = crate::nodeactions::actions(&self.session.case, &node, st).into_iter().filter(|a| a.role == crate::nodeactions::Role::Kind).collect();
        crate::nodeactions::draw(ui, Some(&node), &own, &mut out, &mut crate::nodeactions::none);
        ui.separator();
        crate::tree::mesh_actions(ui, &m, self.can_mesh(&name), self.running(), &mut out);
        ui.separator();
        let why = "Stop the run before adding a mesh";
        if ui.add_enabled(!self.running(), egui::Button::new("Import mesh file (Gmsh, OpenFOAM)…")).on_disabled_hover_text(why).clicked() {
            out.push(Command::ImportMesh);
        }
        if ui.add_enabled(!self.running(), egui::Button::new("NACA airfoil, 2D…")).on_disabled_hover_text(why).clicked() {
            out.push(Command::NewAirfoil);
        }
        let ctx = ui.ctx().clone();
        for c in out {
            self.command(&ctx, c);
        }
    }

    /// Bring a 3D scene to the front when something with a place in it is selected (a boundary,
    /// a part, a region, a derived part), so its highlight is seen: keep the active tab if it
    /// already is a 3D scene, else open the geometry.
    fn show_geometry(&mut self) {
        let is_scene = |n: &NodeId| matches!(n, NodeId::Obj(Kind::Scene, name) if self.session.case.scenes.by_name(name).is_some());
        if self.tabs.get(self.active).is_some_and(is_scene) {
            return;
        }
        let geo = self.session.case.scenes.iter().find(|s| s.kind == SceneKind::Geometry).map(|s| NodeId::Obj(Kind::Scene, s.name.clone()));
        if let Some(g) = geo {
            let sel = self.selected.clone();
            self.open_tab(g);
            self.selected = sel;
        }
    }

    fn open_tab(&mut self, n: NodeId) {
        match self.tabs.iter().position(|t| *t == n) {
            Some(i) => self.active = i,
            None => {
                self.tabs.push(n.clone());
                self.active = self.tabs.len() - 1;
            }
        }
        self.selected = n;
    }

    /// Picking in a 3D view must not leave Focus. Explicit edit commands also open the browser.
    fn select_node(&mut self, n: NodeId) {
        if crate::pick::of_node(&n, &self.session.case).shows_in_geometry(&self.session.case) {
            self.show_geometry();
        }
        self.select_one(n);
    }

    fn select_one(&mut self, n: NodeId) {
        self.selection.clear();
        self.anchor = Some(n.clone());
        self.selected = n;
    }

    /// Jump to a single object's properties, even when the tree or a multi-selection hid them.
    fn show_properties(&mut self, n: NodeId) {
        self.show_browser();
        self.select_one(n);
        self.reveal = true;
    }

    /// Apply what the tree asked for.
    fn command(&mut self, ctx: &egui::Context, c: Command) {
        match c {
            Command::Select(n) => {
                if self.prefs.workspace == crate::prefs::Workspace::Focus {
                    self.show_browser();
                    self.reveal = true;
                }
                self.select_node(n);
            }
            Command::SelectToggle(n) => self.select_toggle(n),
            Command::SelectRange(n) => self.select_range(n),
            Command::Open(n) => self.open_tab(n),
            Command::FoldAll(open) => self.fold_all(open),
            Command::Activate(n) => {
                self.command(ctx, Command::Select(n));
                self.node_act(ctx, crate::nodeactions::Role::Default);
            }
            Command::Edit(e) => self.edit(e),
            Command::CreateReport => self.report_window.open_for(&self.session),
            Command::RenderInBlender(name) => self.blender.open_for(&name),
            Command::OpenFieldFunctions => self.field_functions.open = true,
            Command::ShowReportValue(name) => self.show_report_value(&name),
            Command::Dialog(d) => self.setup_dialogs.open(d, &self.session.case),
            Command::ExtractTable(name) => {
                self.open_tab(NodeId::obj(Kind::Table, &name));
                self.extract_table(&name);
            }
            Command::ExportTable(name) => self.export_table(&name, false),
            Command::ImportTable => {
                if let Some(p) = rfd::FileDialog::new().add_filter("CSV file", &["csv", "CSV", "txt", "dat"]).pick_file() {
                    self.exec_command("table.import", serde_json::json!({ "path": p }), true);
                }
            }
            Command::ImportFieldFunctions => {
                if let Some(p) = rfd::FileDialog::new().add_filter("Field functions", &["toml"]).pick_file() {
                    self.field_function_command("field_function.import", serde_json::json!({ "path": p }));
                }
            }
            Command::ProbeSetFromFile => {
                if let Some(p) = rfd::FileDialog::new().set_title("Points of the probe set: a CSV file of X, Y, Z in metres").add_filter("CSV", &["csv", "txt"]).pick_file() {
                    let name = p.file_stem().map_or("Probe set".to_string(), |n| n.to_string_lossy().to_string());
                    match self.exec("report.probe_set", serde_json::json!({ "name": name, "path": p })) {
                        Ok(r) => {
                            self.info(format!("added a probe set of {} points (Ctrl+Z takes it back as one step)", r["points"]));
                            self.after_agent();
                        }
                        Err(e) => self.error(format!("report.probe_set: {e}")),
                    }
                }
            }
            Command::ExportFieldFunctions => {
                if let Some(p) = rfd::FileDialog::new().add_filter("Field functions", &["toml"]).set_file_name("field_functions.toml").save_file() {
                    self.field_function_command("field_function.export", serde_json::json!({ "path": p }));
                }
            }
            Command::StartRename(n) if n.exists(&self.session.case) => {
                self.renaming = Some((n.clone(), n.label()));
                self.focus_rename = true;
            }
            Command::StartRename(_) => {}
            Command::FinishRename(n, new) => {
                self.renaming = None;
                // with the command of the node's Rename entry (see crate::nodeactions)
                self.rename_node(&n, &new);
            }
            Command::Copy(paths) => self.copy_nodes(ctx, paths),
            Command::Paste(params) => self.ask_paste(ctx, params),
            Command::PasteValues => self.ask_paste(ctx, serde_json::json!({ "values": true })),
            Command::PasteView(scene) => self.ask_paste(ctx, serde_json::json!({ "view_scene": scene })),
            Command::Explain(word) => self.explain(ctx, &word),
            Command::Exec(id, p) => self.exec_command(&id, p, true),
            Command::NewFieldScene(s) => self.new_field_scene(s),
            Command::NewDerivedPart(k) => self.new_derived_part(k),
            Command::ShowPartInScene(name) => self.show_part_in_scene(&name),
            Command::ShowInScene(id, p) => self.show_in_scene(&id, p),
            Command::CancelRename => self.renaming = None,
            Command::ImportStl => self.import_dialog(),
            Command::PickPartFile { part, design } => self.pick_part_file(part, design),
            Command::StudyPart(target) => {
                let key = fluidcraft_api::study::first_of_part(&self.session.case, &target).unwrap_or(target);
                self.study.add_input(&mut self.session, &key);
                self.open_tab(NodeId::Study);
            }
            Command::Models(name) => self.models_window.open_for(&name),
            Command::ImportMesh | Command::NewAirfoil if self.running() => self.note("Stop the run before adding a mesh"),
            Command::ImportMesh => {
                if let Some(p) = pick_mesh_file() {
                    self.mesh_import = Some(crate::meshimport::ImportDialog::open(p, ctx));
                }
            }
            Command::NewAirfoil => self.airfoil = Some(Default::default()),
            Command::GenerateMesh(n) => {
                if self.running() {
                    self.note("Stop the run before generating the mesh");
                } else if self.mesh_job.is_some() {
                    self.info("wait for the mesh being made");
                } else if self.can_mesh(&n) {
                    self.generate_mesh(ctx, &n);
                } else {
                    self.error(format!("{n} cannot be made yet: import a part first"));
                }
            }
            Command::ClearMesh(n) => self.clear_mesh(&n),
            Command::CheckMesh(n) => self.check_mesh(ctx, &n),
            Command::ExportMesh(n, foam) => self.export_mesh(&n, foam),
        }
    }

    /// Change the case, then select what changed and keep tabs pointing at live objects.
    fn edit(&mut self, e: Edit) {
        let params = serde_json::to_value(&e).unwrap_or_default();
        self.edit_with(e, params);
    }

    /// [`App::edit`] with the parameters `params` of its command, which may leave a choice to the case.
    fn edit_with(&mut self, e: Edit, params: serde_json::Value) {
        let id = e.id();
        let renamed = match &e {
            Edit::Rename { kind, name, .. } => Some(NodeId::obj(*kind, name)),
            _ => None,
        };
        let deleting = match &e {
            Edit::Delete { name, .. } => Some(name.clone()),
            _ => None,
        };
        self.reveal = true;
        // through the command layer, as an agent would: journal, undo point, autosave
        let r = self.exec(id, params).and_then(|o| serde_json::from_value::<fluidcraft::case::Touched>(o["touched"].clone()).map_err(|e| e.to_string()));
        match r {
            Ok(t) => {
                if let Some(old) = renamed {
                    let new = NodeId::obj(t.kind.unwrap(), &t.name);
                    for tab in &mut self.tabs {
                        if *tab == old {
                            *tab = new.clone();
                        }
                    }
                    self.selected = new;
                } else if let Some(gone) = deleting {
                    self.info(format!("deleted \"{gone}\"{}", crate::undo::hint(&self.session)));
                    self.tabs.retain(|t| t.exists(&self.session.case));
                    self.active = self.active.min(self.tabs.len().saturating_sub(1));
                    if !self.selected.exists(&self.session.case) {
                        self.selected = crate::setuptree::home(&self.session.case);
                    }
                } else if let Some(k) = t.kind {
                    let n = NodeId::obj(k, &t.name);
                    // a new plot or scene opens right away, as in other workbenches
                    if id.ends_with(".add") && n.is_view() {
                        self.open_tab(n);
                    } else if id.ends_with(".add") || id.ends_with(".duplicate") {
                        self.show_properties(n);
                    } else {
                        self.selected = n;
                    }
                } else if id == "solver.set" {
                    self.selected = NodeId::Solver;
                    self.info(format!("solver: {}", t.name));
                }
            }
            Err(m) => self.error(m),
        }
    }

    /// Run a command on field functions that their window, the tree or a panel asked for;
    /// what goes wrong shows in the window as well as in the output.
    fn field_function_command(&mut self, id: &str, params: serde_json::Value) {
        match self.exec(id, params) {
            Ok(r) => {
                match id {
                    "field_function.export" => self.info(format!("wrote {}", r["wrote"].as_str().unwrap_or(""))),
                    "field_function.import" => {
                        let names: Vec<&str> = r["added"].as_array().into_iter().flatten().filter_map(|n| n.as_str()).collect();
                        self.info(if names.is_empty() { "imported no field function: the case has them all already".to_string() } else { format!("imported field functions: {}", names.join(", ")) });
                    }
                    "field_function.delete" => self.info(format!("deleted \"{}\" (Ctrl+Z to undo)", r["deleted"].as_str().unwrap_or(""))),
                    _ => {}
                }
                if let Some(p) = r["problem"].as_str() {
                    self.field_functions.problem = Some(p.to_string());
                }
                self.after_agent();
            }
            Err(e) => {
                self.field_functions.problem = Some(e.clone());
                self.error(format!("{id}: {e}"));
            }
        }
    }

    /// The properties of a field function: its expression and unit (set when let go), what it
    /// gives, and what uses it.
    fn field_function_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(f) = self.session.case.field_functions.by_name(name).cloned() else {
            return;
        };
        let catalog = fluidcraft_api::scenes::catalog(&self.session.case, self.field_views.fields.as_deref());
        let users = self.session.case.field_users(name);
        let mut asked = None;
        let mut select = None;
        // the changes the fields make, as commands: object.rename and object.patch
        let mut rename = None;
        grid(ui, &mut |ui| {
            field(ui, "Name").on_hover_text("The name the field has in colour-by lists, expressions and scenes; renaming follows it everywhere (F2 in the tree does the same)");
            let id = ui.make_persistent_id(("field function name", name));
            let mut text: String = ui.data_mut(|d| d.get_temp(id)).unwrap_or_else(|| f.name.clone());
            let r = ui.add(egui::TextEdit::singleline(&mut text).desired_width(180.0));
            if r.lost_focus() && text.trim() != f.name && !text.trim().is_empty() {
                rename = Some(text.trim().to_string());
            }
            if r.has_focus() {
                ui.data_mut(|d| d.insert_temp(id, text));
            } else {
                ui.data_mut(|d| d.remove::<String>(id));
            }
            ui.end_row();
            field(ui, "Expression").on_hover_text("Write a field as $Name or ${Name with spaces}; Tools > Field functions lists the fields and functions");
            let id = ui.make_persistent_id(("field function expression", name));
            let mut text: String = ui.data_mut(|d| d.get_temp(id)).unwrap_or_else(|| f.expression.clone());
            let r = ui.add(egui::TextEdit::singleline(&mut text).font(egui::TextStyle::Monospace).desired_width(260.0));
            if r.lost_focus() && text != f.expression {
                asked = Some(serde_json::json!({ "kind": Kind::FieldFunction, "name": name, "path": "/expression", "value": text }));
            }
            if r.has_focus() {
                ui.data_mut(|d| d.insert_temp(id, text));
            } else {
                ui.data_mut(|d| d.remove::<String>(id));
            }
            ui.end_row();
            field(ui, "Unit").on_hover_text("Shown on colour bars; empty: worked out from the expression where it can be");
            let id = ui.make_persistent_id(("field function unit", name));
            let mut unit: String = ui.data_mut(|d| d.get_temp(id)).unwrap_or_else(|| f.unit.clone());
            let r = ui.add(egui::TextEdit::singleline(&mut unit).hint_text("auto").desired_width(80.0));
            if r.lost_focus() && unit != f.unit {
                asked = Some(serde_json::json!({ "kind": Kind::FieldFunction, "name": name, "path": "/unit", "value": unit.trim() }));
            }
            if r.has_focus() {
                ui.data_mut(|d| d.insert_temp(id, unit));
            } else {
                ui.data_mut(|d| d.remove::<String>(id));
            }
            ui.end_row();
            field(ui, "Gives");
            match crate::fieldfunctions::gives(&catalog, name) {
                Some(Ok(g)) => {
                    ui.colored_label(crate::preflight::ok_text(ui), g);
                }
                Some(Err(e)) => {
                    ui.colored_label(crate::preflight::warning_text(ui), e);
                }
                None => {
                    ui.weak("—");
                }
            }
            ui.end_row();
            field(ui, "Used by").on_hover_text("The scenes, derived parts and field functions that read it: it cannot be deleted while any does");
            ui.vertical(|ui| {
                if users.is_empty() {
                    ui.weak("nothing yet");
                }
                for (k, n) in &users {
                    if ui.link(format!("{} \"{n}\"", fluidcraft::case::kind_word(*k))).clicked() {
                        select = Some(NodeId::obj(*k, n));
                    }
                }
            });
            ui.end_row();
        });
        in_row(ui, |ui| {
            if ui.button("Open editor").on_hover_text("Tools > Field functions: every function, with the fields and functions you can write").clicked() {
                self.field_functions.open = true;
            }
            if ui.button("Copy expression").clicked() {
                ui.ctx().copy_text(f.expression.clone());
            }
        });
        if let Some(p) = asked {
            self.field_function_command("object.patch", p);
        }
        if let Some(new_name) = rename {
            self.edit(Edit::Rename { kind: Kind::FieldFunction, name: name.to_string(), new_name });
        }
        if let Some(n) = select {
            self.show_properties(n);
        }
    }

    /// Run a command on the session, as an agent would. Returns its JSON result.
    fn exec(&mut self, id: &str, params: serde_json::Value) -> Result<serde_json::Value, String> {
        // a field's edit that waits goes first: it is a step of its own
        if let Some(r) = self.edits.flush(&mut self.session) {
            self.edit_settled(r);
        }
        self.commanded = true;
        let r = fluidcraft_api::execute(&mut self.session, id, params).map(|o| o.json).map_err(|e| e.message);
        self.edits.rebase(&self.session.case);
        // another mesh: what followed it
        for line in r.as_ref().ok().filter(|_| another_mesh(id)).and_then(|r| r["notes"].as_array()).into_iter().flatten().filter_map(|l| l.as_str()) {
            self.info(line);
        }
        r
    }

    /// Undo (or redo) the last change and say what it was. While a run goes only a step on what
    /// the run takes as it goes (stopping criteria, reports, plots, scenes, derived parts, field
    /// functions) can be undone; for any other the status bar says it waits until the run stops.
    fn undo(&mut self, redo: bool) {
        self.undo_steps(redo, 1);
    }

    /// Undo (or redo) `steps` steps at once, as a click in Edit > History… does.
    fn undo_steps(&mut self, redo: bool, steps: usize) {
        let word = if redo { "Redo" } else { "Undo" };
        let live = if self.running() { self.session.live_steps(redo, steps) } else { steps };
        if live < steps {
            // the first step on the way that a run cannot take as it goes
            let list = self.session.history.steps(&self.session.case);
            if let Some(t) = list.iter().find(|t| t.undone == redo && t.steps == if redo { live + 1 } else { live }) {
                self.note(format!("{word} waits until the run stops: {}", t.label));
            }
            return;
        }
        let id = if redo { "case.redo" } else { "case.undo" };
        match self.exec(id, serde_json::json!({ "steps": steps })) {
            Ok(r) => {
                let what = r[if redo { "redone" } else { "undone" }].as_str().unwrap_or("").to_string();
                self.info(format!("{}: {what}", if redo { "redo" } else { "undo" }));
                self.after_agent();
            }
            Err(e) => self.info(e),
        }
    }

    /// Do what Edit > History… asked for: go to a step, save the journal as a macro or play one.
    fn history_act(&mut self, a: crate::history::Act) {
        use crate::history::Act;
        match a {
            Act::Go { redo, steps } => self.undo_steps(redo, steps),
            Act::SaveMacro => {
                let Some(path) = rfd::FileDialog::new().set_title("Save the journal as a macro").add_filter("FluidCraft macro", &[crate::macros::EXT, "jsonl"]).set_file_name(crate::macros::default_name()).save_file() else { return };
                match self.exec("journal.save", serde_json::json!({ "path": path, "comments": true })) {
                    Ok(r) => {
                        self.recent_macros.push(&path);
                        self.info(format!("saved {} commands as a macro: {}", r["commands"], path.display()))
                    }
                    Err(e) => self.error(e),
                }
            }
            Act::PlayMacro => self.play_macro_dialog(),
        }
    }

    /// Tools > Macro: record the commands you do and play them again.
    fn macro_menu(&mut self, ui: &mut egui::Ui) {
        ui.menu_button("Macro", |ui| {
            match &self.macro_rec {
                None => {
                    if ui.button("Start recording").on_hover_text("Remember what you do from here on; Stop and save… writes it as a macro to play again").clicked() {
                        self.macro_rec = Some(crate::macros::Recorder::start(self.session.history.last_seq()));
                        self.note("Macro: recording started");
                        ui.close();
                    }
                }
                Some(r) => {
                    let paused = r.is_paused();
                    if ui.button(if paused { "Resume recording" } else { "Pause recording" }).on_hover_text("What you do while paused is left out of the macro").clicked() {
                        let seq = self.session.history.last_seq();
                        if let Some(r) = &mut self.macro_rec {
                            if paused {
                                r.resume(seq);
                            } else {
                                r.pause(seq);
                            }
                        }
                        self.info(if paused { "Macro: recording resumed" } else { "Macro: recording paused" });
                        ui.close();
                    }
                    if ui.button("Stop and save…").on_hover_text("Write the commands since the start to a macro file (.fcj)").clicked() {
                        self.stop_recording();
                        ui.close();
                    }
                }
            }
            ui.separator();
            let recording = self.macro_rec.is_some();
            let playing = self.macro_play.is_some();
            let play = ui.add_enabled(!recording && !playing, egui::Button::new("Play…")).on_hover_text("Run the commands of a macro, each a step Undo takes back; a line that fails stops the play and says why").on_disabled_hover_text(if recording { "Stop recording first" } else { "A macro is playing" });
            if play.clicked() {
                self.play_macro_dialog();
                ui.close();
            }
            ui.add_enabled_ui(!recording && !playing, |ui| {
                ui.menu_button("Recent macros", |ui| {
                    if self.recent_macros.is_empty() {
                        ui.weak("Macros you save or play show up here.");
                    }
                    for (path, there) in self.recent_macros.entries() {
                        let (name, dir) = crate::recent::split(&path);
                        let r = ui.add_enabled(there, egui::Button::new(name)).on_hover_text(path.display().to_string()).on_disabled_hover_text(format!("{}\nnot found: moved or deleted ({dir})", path.display()));
                        if r.clicked() {
                            self.play_macro(&path);
                            ui.close();
                        }
                        r.context_menu(|ui| {
                            if ui.button("Remove from the list").clicked() {
                                self.recent_macros.remove(&path);
                                ui.close();
                            }
                        });
                    }
                });
            });
        });
    }

    /// Stop recording: ask where to save the macro and write the commands since the start. The
    /// recording goes on when the dialog is cancelled.
    fn stop_recording(&mut self) {
        let Some(rec) = &self.macro_rec else { return };
        let Some(path) = rfd::FileDialog::new().set_title("Save the recorded macro").add_filter("FluidCraft macro", &[crate::macros::EXT]).set_file_name(crate::macros::default_name()).save_file() else { return };
        let params = rec.save_params(self.session.history.last_seq(), &path);
        match self.exec("journal.save", params) {
            Ok(r) => {
                self.macro_rec = None;
                self.recent_macros.push(&path);
                self.note(format!("Macro: saved {} commands to {}", r["commands"], path.display()));
            }
            Err(e) => self.error(e),
        }
    }

    fn play_macro_dialog(&mut self) {
        let Some(path) = rfd::FileDialog::new().set_title("Play a macro").add_filter("FluidCraft macro", &[crate::macros::EXT, "jsonl"]).pick_file() else { return };
        self.play_macro(&path);
    }

    /// Start playing the macro in `path`; the lines run a few per frame ([`Studio::macro_frame`]).
    fn play_macro(&mut self, path: &Path) {
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| path.display().to_string());
        let parsed = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display())).and_then(|t| fluidcraft_api::macros::Player::parse(&t));
        match parsed {
            Ok(player) if player.is_empty() => self.error(format!("Macro {name} has no commands")),
            Ok(player) => {
                self.recent_macros.push(path);
                self.info(format!("Macro: playing {name} ({} commands)", player.len()));
                self.macro_play = Some(crate::macros::Playing { name, player, failure: None });
            }
            Err(e) => self.error(format!("Macro {name}: {e}")),
        }
    }

    /// Once a frame: write the commands a recording has gained to the Output window, and play
    /// the next lines of the macro being played (waiting while a failed line asks Continue or Stop).
    fn macro_frame(&mut self, ctx: &egui::Context) {
        if let Some(rec) = &mut self.macro_rec {
            for l in rec.new_lines(self.session.history.entries()) {
                self.log.push((false, l));
            }
        }
        let Some(play) = &mut self.macro_play else { return };
        if let Some(f) = play.failure.clone() {
            let (mut go, mut stop) = (false, false);
            egui::Window::new("Macro stopped").collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                ui.label(format!("{}: line {} ({}) failed", play.name, f.line, f.command));
                ui.colored_label(crate::preflight::error_text(ui), &f.error);
                ui.weak(format!("{} of {} commands have been played.", play.player.position(), play.player.len()));
                ui.horizontal(|ui| {
                    go = ui.add_enabled(!play.player.finished(), egui::Button::new("Continue")).on_hover_text("Go on with the next line").clicked();
                    stop = ui.button("Stop").on_hover_text("Leave the rest of the macro; what was played stays, each command a step Undo takes back").clicked();
                });
            });
            if go {
                play.failure = None;
            } else if stop || play.player.finished() {
                let (ok, failed) = play.player.counts();
                let text = format!("Macro: stopped {} at {}: {ok} commands ran, {failed} failed", play.name, f.describe());
                self.macro_play = None;
                self.error(text);
            }
            ctx.request_repaint();
            return;
        }
        self.commanded = true;
        let played = play.player.step(&mut self.session, crate::macros::LINES_PER_FRAME);
        let name = play.name.clone();
        let (ok, failed) = play.player.counts();
        match played {
            fluidcraft_api::macros::Played::More => {}
            fluidcraft_api::macros::Played::Done => {
                self.macro_play = None;
                self.note(format!("Macro: played {name}: {ok} commands ran (Undo takes them back one by one)"));
            }
            fluidcraft_api::macros::Played::Failed(f) => {
                self.error(format!("Macro {name}: {}", f.describe()));
                if let Some(p) = &mut self.macro_play {
                    p.failure = Some(f);
                }
            }
        }
        if failed > 0 && self.macro_play.is_none() {
            self.error(format!("Macro: {name} finished with {failed} failed lines"));
        }
        self.after_agent();
        ctx.request_repaint();
    }

    /// The chips of the status bar for a recording or a play, each with its button.
    fn macro_status(&mut self, ui: &mut egui::Ui) {
        if let Some(r) = &self.macro_rec {
            let paused = r.is_paused();
            let colour = egui::Color32::from_rgb(210, 40, 40);
            ui.label(RichText::new(if paused { "● Recording paused" } else { "● Recording" }).color(colour).strong()).on_hover_text("Tools > Macro: what you do is recorded; Stop and save… writes the macro");
            if ui.small_button("Stop").on_hover_text("Stop recording and save the macro").clicked() {
                self.stop_recording();
            }
            ui.separator();
        }
        if let Some(p) = &self.macro_play {
            ui.label(RichText::new(p.player.progress_text()).strong()).on_hover_text(format!("Macro {}", p.name));
            if ui.small_button("Cancel").on_hover_text("Stop the play after the line that is running; what was played stays").clicked() {
                let name = p.name.clone();
                let played = p.player.position();
                self.macro_play = None;
                self.note(format!("Macro: cancelled {name} after {played} lines"));
            }
            ui.separator();
        }
    }

    /// What is this?: the glossary at the word under the mouse or of the field being typed in
    /// (`here`, for F1), else at what the selected node is.
    fn what_is_this(&mut self, ctx: &egui::Context, here: bool) {
        let at = if here { crate::help::term_here(ctx, &self.session.case) } else { None };
        match at.or_else(|| crate::help::node_term(&self.selected, &self.session.case)) {
            Some(t) => self.glossary.show_term(t.term),
            None => self.glossary.open = true,
        }
        ctx.request_repaint();
    }

    /// Do what a notice's button asked for (a run's Show log opens in the notices' own window).
    fn notice_act(&mut self, ctx: &egui::Context, a: crate::notice::Act) {
        use crate::notice::{Act, Source};
        match a {
            Act::Results(Source::Run { .. }) => {
                // the plots, the first in front; else the first report, whose panel has its value
                self.start_page = false;
                let plots: Vec<NodeId> = self.session.case.monitors.iter().map(|m| NodeId::obj(Kind::Monitor, &m.name)).collect();
                for n in plots.iter().rev() {
                    self.open_tab(n.clone());
                }
                if let (true, Some(r)) = (plots.is_empty(), self.session.case.reports.get(0)) {
                    self.show_properties(NodeId::obj(Kind::Report, &r.name));
                }
            }
            Act::Results(Source::Job { run_dir, .. }) => self.states.show_folder(run_dir),
            Act::Results(Source::Study) => {
                self.start_page = false;
                self.open_tab(NodeId::Study);
            }
            Act::Results(Source::WindComfort) => self.wind_comfort.open = true,
            Act::Log(Source::Job { .. }) => self.jobs.open = true,
            Act::Log(_) => {}
        }
        ctx.request_repaint();
    }

    /// Where the solver's mesh stands, as the check in the background last found it.
    fn solver_mesh(&self) -> Option<&fluidcraft_api::mesh::MeshStatus> {
        self.mesh_status.get(&self.session.case.solver.mesh)
    }

    /// What a run of the case as it is now will cost, once that is known.
    fn run_cost(&self) -> Option<crate::preflight::Cost> {
        crate::preflight::Cost::of(&self.session, self.solver_mesh())
    }

    /// The problems before a run: the case's own and the generated mesh being out of date (from
    /// the statuses the tree keeps, so it costs nothing).
    fn preflight_issues(&self) -> Vec<fluidcraft::case::CaseIssue> {
        let mut v = self.mesh_status.advice(&self.session).0;
        v.extend(self.solver_mesh().and_then(fluidcraft_api::mesh::stale_issue));
        v
    }

    /// Apply the fix of an issue, taken from a fresh check (a stale list could undo earlier
    /// fixes).
    fn apply_fix(&mut self, rule: &str, node: &str) {
        let fresh = self.preflight_issues();
        let Some(f) = fresh.into_iter().find(|i| i.rule == rule && i.node.0 == node).and_then(|i| i.fix) else {
            self.info("that problem is already gone");
            return;
        };
        self.fix(&f);
        self.after_agent();
    }

    /// Carry out the fix `f` and say what it did; whether it went.
    fn fix(&mut self, f: &fluidcraft::case::Fix) -> bool {
        match self.exec(&f.command, f.params.clone()) {
            Ok(r) => {
                self.info(format!("fixed: {}", f.label));
                // (what followed another mesh is told already)
                if !another_mesh(&f.command) {
                    self.notes(&r);
                }
                true
            }
            Err(e) => {
                self.error(format!("{}: {e}", f.label));
                false
            }
        }
    }

    /// Problems at this node (or under it), each with its fix button.
    fn node_issues(&mut self, ui: &mut egui::Ui, node: &NodeId) {
        let all = self.mesh_status.advice(&self.session).0;
        let list: Vec<_> = crate::tree::issues_at(&all, node).into_iter().filter(|i| i.severity != fluidcraft::case::Severity::Info).cloned().collect();
        let mut fix = None;
        for i in &list {
            let c = if i.is_error() { crate::preflight::error_text(ui) } else { crate::preflight::warning_text(ui) };
            ui.horizontal_wrapped(|ui| {
                ui.colored_label(c, crate::preflight::lead(i));
                if let Some(f) = &i.fix {
                    if ui.button(&f.label).on_hover_text(format!("command {}", f.command)).clicked() {
                        fix = Some((i.rule.clone(), i.node.0.clone()));
                    }
                }
            });
            // the plain sentence leads; what exactly is the matter, with the numbers, follows
            if let Some(d) = crate::preflight::details(i) {
                ui.weak(d);
            }
        }
        if !list.is_empty() {
            ui.separator();
        }
        if let Some((rule, node)) = fix {
            self.apply_fix(&rule, &node);
        }
    }

    /// The grids of a lattice with `cells` across the part, coarsest first, when a part is loaded,
    /// in the tunnel the run makes (the region's domain when you set one).
    fn lattice(&self, cells: usize) -> Option<Vec<Grid>> {
        let o = TunnelOpts { cells, ..self.session.case.tunnel_opts() };
        self.part_size.map(|sz| grids_of(sz.map(|v| v * o.scale), &o))
    }

    /// Time step and flow-through time of the run as set up now, s: the lattice's, or a
    /// finite-volume run's in time; `None` for a steady run, which counts iterations.
    fn timing(&self) -> Option<(f64, f64)> {
        let s = self.session.case.tunnel.scale;
        fluidcraft_api::run::timing(&self.session.case, self.part_size.map(|sz| sz.map(|v| v * s)))
    }

    /// A report's row of the Report values table, as report.get gives it: its latest value and
    /// mean over the last quarter of the run, and when a report the run does not sample yet gets
    /// values (`pending`); a report that needs no run has its value from the part's geometry,
    /// also before a run.
    fn report_row(&self, r: &Report) -> Option<fluidcraft_api::report_table::Row> {
        self.answers.rows.iter().find(|x| x.name == r.name).cloned()
    }

    /// The window's keys, as [`crate::keys::KEYS`] has them. Unless a text field has the keyboard,
    /// Enter, F2, Ctrl+D, Ctrl+C, Ctrl+V and Del act on the selected node, as its menu does.
    fn shortcuts(&mut self, ctx: &egui::Context) {
        use crate::keys::{consume, pressed, Do};
        // Ctrl+S of the last frame, now that the field being typed in has taken its value
        if let Some(save_as) = self.save_next.take() {
            if save_as {
                self.save_as(false);
            } else {
                self.save();
            }
        }
        // a dialog that asks something has the keys
        if self.newcase.open || self.import_settings.open || self.ask_save.is_some() || self.solution.asking() || self.recovery_view.asking() {
            return;
        }
        if self.poll_paste(ctx) {
            return;
        }
        if ctx.input(|i| pressed(i, Do::Settings)) {
            self.settings.open_at(settings::Page::Appearance);
        }
        if ctx.input(|i| pressed(i, Do::Search)) {
            self.palette.toggle();
            return;
        }
        // taken, so the 3D view does not read it as F (fit)
        if !self.start_page && ctx.input_mut(|i| consume(i, Do::Find)) {
            self.palette.open = false;
            self.show_browser();
            self.tree_filter.find();
            return;
        }
        let (new, open, save, save_as) = ctx.input(|i| (pressed(i, Do::NewCase), pressed(i, Do::OpenCase), pressed(i, Do::Save), pressed(i, Do::SaveAs)));
        if new {
            self.ask(Pending::NewCase(Some(0)));
            return;
        }
        if open {
            self.ask(Pending::Open(None));
            return;
        }
        if save || save_as {
            // a field being typed in takes its value as it loses the keyboard: save in the next
            // frame, after it has
            if crate::keys::drop_focus(ctx) {
                self.save_next = Some(save_as);
            } else if save_as {
                self.save_as(false);
            } else {
                self.save();
            }
            return;
        }
        // Back and Forward through the selections (Alt+Left, Alt+Right, the mouse's buttons)
        self.nav_keys(ctx);
        if ctx.egui_wants_keyboard_input() || self.renaming.is_some() || self.palette.open || self.start_page {
            return;
        }
        // Run and Step, as the Solution menu and the toolbar's hover texts say
        let (run, step) = ctx.input_mut(|i| (consume(i, Do::Run), consume(i, Do::Step)));
        if run || step {
            // a key that cannot act says why, as the toolbar's buttons do on hover
            let what = if run { "Run" } else { "Step" };
            match (self.running(), self.run_blocker()) {
                (true, _) => self.note(format!("{what}: the case is running; Stop it first")),
                (false, Some(why)) => self.note(format!("{what}: {why}")),
                (false, None) => self.solution_act(ctx, if run { crate::solution::Act::Run } else { crate::solution::Act::Step }),
            }
            return;
        }
        let (undo, redo) = ctx.input(|i| (pressed(i, Do::Undo), pressed(i, Do::Redo)));
        if undo || redo {
            self.undo(redo);
            return;
        }
        // Enter is the Run of the summary before a run while it shows; the tree's keys wait
        if self.preflight {
            return;
        }
        // Enter, F2, Ctrl+D, Ctrl+C, Ctrl+V and Del do what the selected node's menu offers
        if self.prefs.workspace != crate::prefs::Workspace::Focus {
            self.node_keys(ctx);
        } else if ctx.input(|i| pressed(i, Do::SelectOne)) {
            self.selection.clear();
        }
    }

    fn save(&mut self) {
        match self.session.case_path.clone() {
            Some(p) => self.save_case(&p),
            None => self.save_as(false),
        }
    }

    /// Ask for a file and save the case there: Save as goes on working on the new file, Save a
    /// copy (`copy`) writes the copy and goes on with the case's own file.
    fn save_as(&mut self, copy: bool) {
        let own = self.session.case_path.clone();
        let name = crate::recent::save_name(own.as_deref(), copy);
        let mut dlg = rfd::FileDialog::new().add_filter("FluidCraft case", &["toml"]).set_file_name(name).set_title(if copy { "Save a copy" } else { "Save case as" });
        if let Some(d) = own.as_ref().and_then(|p| p.parent()) {
            dlg = dlg.set_directory(d);
        }
        let Some(p) = dlg.save_file() else { return };
        if !copy {
            self.save_case(&p);
            return;
        }
        match self.exec("case.save", serde_json::json!({ "path": p, "copy": true })) {
            Ok(r) => {
                self.notes(&r);
                self.info(format!("saved a copy as {}; still working on {}", p.display(), own.map(|o| o.display().to_string()).unwrap_or_else(|| "the unsaved case".into())));
            }
            Err(e) => self.error(e),
        }
    }

    /// Ask for a run: the summary first when something needs a look, else start.
    fn request_run(&mut self, ctx: &egui::Context) {
        if self.running() {
            return;
        }
        if let Some(m) = self.session.missing_for_run() {
            self.error(format!("cannot run: {m}"));
            return;
        }
        if crate::preflight::needs_summary(&self.preflight_issues(), self.run_cost().as_ref()) {
            self.preflight = true;
        } else {
            self.start(ctx);
        }
    }

    /// The Solution menu: Initialize, Run, Step, Stop, Start over, Clear solution…, Jobs….
    fn solution_menu(&mut self, ui: &mut egui::Ui) {
        use crate::solution::Pick;
        let st = self.solution_state(self.run_blocker());
        match crate::solution::menu(ui, &st, self.session.run.is_some()) {
            Some(Pick::Act(a)) => self.solution_act(&ui.ctx().clone(), a),
            Some(Pick::Clear) => self.solution.ask_clear(),
            Some(Pick::Jobs) => self.jobs.open = true,
            None => {}
        }
    }

    /// Why no run can start now: an error in the case, or something missing (a part).
    fn run_blocker(&self) -> Option<String> {
        if self.session.study.as_ref().is_some_and(|h| h.running()) {
            return Some("A parameter study is running: wait for it, or stop it in the Study tab".into());
        }
        if self.session.wind_comfort.as_ref().is_some_and(|h| h.running()) {
            return Some("A wind comfort study is running: wait for it, or stop it in Tools > Wind comfort".into());
        }
        let blocker = self.session.case.check().into_iter().find(|i| i.error).map(|i| i.message);
        // a finite-volume run on an imported mesh needs no part: the mesh file holds the geometry
        blocker.or_else(|| self.session.missing_for_run().map(|m| upper_first(&m)))
    }

    /// Where the solution stands, for the toolbar's run buttons. `blocker`: why no run can start.
    fn solution_state(&self, blocker: Option<String>) -> crate::solution::State {
        use crate::solution::Kept;
        let live = self.session.live_solution();
        let (run, step, kept) = match self.kept_solution() {
            Some((run, step)) => (run.into(), step as usize, Kept::OfRun(run)),
            None => (self.session.run_number(), self.session.run.as_ref().map_or(0, |r| r.progress(|p| p.step)), Kept::InMemory),
        };
        crate::solution::State {
            running: self.running(),
            live,
            outdated: live.then(|| self.session.solution_outdated()).flatten(),
            step,
            what: crate::solution::step_word(self.plotted_kind()),
            blocker,
            step_size: self.session.case.solver.step_size(),
            run,
            kept,
        }
    }

    /// Do what Initialize, Run, Step, Stop or Start over asked for: Initialize, and Run and Step
    /// on a solution, go through `run.initialize`, `run.more` and `run.step`, as an agent would.
    fn solution_act(&mut self, ctx: &egui::Context, a: crate::solution::Act) {
        use crate::solution::Act;
        let goes_on = self.session.live_solution() && self.session.solution_outdated().is_none();
        match a {
            Act::Run if goes_on => match self.exec(a.command(goes_on), serde_json::json!({})) {
                Ok(r) => self.going_on(r["step_limit"].as_u64().map(|n| n as usize)),
                Err(e) => match fluidcraft_api::run::met_in(&e) {
                    // it has done what it was set to do: what more do you want of it?
                    Some(why) => self.solution.ask_next(why, self.solution_state(None)),
                    None => self.error(format!("cannot run: {e}")),
                },
            },
            Act::Run | Act::StartOver => self.request_run(ctx),
            Act::Initialize => match self.exec(a.command(goes_on), serde_json::json!({})) {
                Ok(_) => {
                    self.begin_run();
                    self.info("initialising the solution: Run and Step go on from it");
                }
                Err(e) => self.error(format!("cannot initialise: {e}")),
            },
            Act::Step => match self.exec(a.command(goes_on), serde_json::json!({})) {
                Ok(r) if r["initialized"] == true => {
                    if let Some(n) = r["note"].as_str() {
                        self.info(n.to_string());
                    }
                    self.begin_run();
                }
                Ok(r) => self.going_on(r["step_limit"].as_u64().map(|n| n as usize)),
                Err(e) => self.error(format!("cannot step: {e}")),
            },
            // run.stop, without waiting for the solver's answer: the window goes on drawing
            Act::Stop => {
                if self.running() {
                    if let Err(e) = self.exec(a.command(goes_on), serde_json::json!({"wait_s": 0})) {
                        self.error(format!("cannot stop: {e}"));
                    }
                }
            }
        }
    }

    /// The question what to do with a run that has met its stopping criterion, while it is open.
    fn ask_next(&mut self, ctx: &egui::Context) {
        use crate::solution::{Act, Next};
        if !self.solution.asking() {
            return;
        }
        let finer = fluidcraft::preflight::level_of(&self.session.case)
            .and_then(|l| l.finer())
            .filter(|_| fluidcraft::preflight::takes_level(&self.session.case))
            .map(|l| (l, self.cost_of(l).map_or(String::new(), |c| c.line())));
        match crate::solution::done_dialog(ctx, &mut self.solution, finer) {
            None => {}
            Some(Next::At(l)) => self.run_at(ctx, l),
            Some(Next::StartOver) => self.solution_act(ctx, Act::StartOver),
            Some(Next::More(n, from)) => self.run_longer(n, from),
        }
    }

    /// Go on with the finished run for `n` steps, whatever its stopping criteria say: with the solution
    /// in memory, or from its restart file.
    fn run_longer(&mut self, n: usize, from: crate::solution::Kept) {
        if from != crate::solution::Kept::InMemory {
            return self.resume(from, Some(n));
        }
        match self.exec("run.more", serde_json::json!({"steps": n})) {
            Ok(r) => self.going_on(r["step_limit"].as_u64().map(|n| n as usize)),
            Err(e) => self.error(format!("cannot run: {e}")),
        }
    }

    /// Run the case at another fidelity.
    fn run_at(&mut self, ctx: &egui::Context, l: fluidcraft::preflight::Level) {
        self.action(ctx, crate::preflight::Action::Level(l));
        self.solution_act(ctx, crate::solution::Act::Run);
    }

    /// What a run at fidelity `l` would cost.
    fn cost_of(&self, l: fluidcraft::preflight::Level) -> Option<crate::preflight::Cost> {
        crate::preflight::Cost::of_levels(&self.session, self.solver_mesh()).into_iter().find(|(x, _)| *x == l).and_then(|(_, c)| c)
    }

    /// Clear the latest run's solution (`run.clear`, as an agent would): its flow in memory with
    /// its history, or only the history the plots show.
    fn clear_solution(&mut self, fields: bool, history: bool) {
        let run = self.session.run_number();
        match self.exec("run.clear", serde_json::json!({"fields": fields, "history": history})) {
            Ok(r) => {
                let folder = r["folder_kept"].as_str().map_or(String::new(), |f| format!("; its folder stays: {f}"));
                if fields {
                    self.forget_run();
                    self.info(format!("cleared the solution of run {run}{folder}"));
                } else {
                    self.info(format!("cleared the history of run {run}: Run goes on with its flow{folder}"));
                }
            }
            Err(e) => self.error(format!("cannot clear the solution: {e}")),
        }
    }

    /// The run's solution is gone (cleared here or by an agent): show no run.
    fn forget_run(&mut self) {
        self.run = None;
        self.slice_xy = None;
        self.slice_xz = None;
        self.field_views.clear();
    }

    /// The run goes on with its solution (Run or Step, here or by an agent) up to step `total`:
    /// it is going again, counting on from its latest step, with the case's criteria and reports.
    fn going_on(&mut self, total: Option<usize>) {
        let from = self.session.run.as_ref().map_or(0, |r| r.progress(|p| p.first_step));
        let sent = Sent::of(&self.session.case);
        if let Some(run) = self.run.as_mut() {
            run.finished = None;
            run.total = total;
            run.first_step = from;
            run.started = std::time::Instant::now();
            run.sent = sent;
        }
    }

    /// Do what the command palette picked.
    fn palette_act(&mut self, ctx: &egui::Context, a: crate::palette::Act) {
        use crate::palette::Act;
        match a {
            Act::Initialize => self.solution_act(ctx, crate::solution::Act::Initialize),
            Act::Run => self.solution_act(ctx, crate::solution::Act::Run),
            Act::Step => self.solution_act(ctx, crate::solution::Act::Step),
            Act::Stop => self.solution_act(ctx, crate::solution::Act::Stop),
            Act::StartOver => self.solution_act(ctx, crate::solution::Act::StartOver),
            Act::ClearSolution if self.running() => self.info("stop the run to clear its solution"),
            Act::ClearSolution => self.solution.ask_clear(),
            Act::ImportPart => self.import_dialog(),
            Act::Save => self.save(),
            Act::SaveAs => self.save_as(false),
            Act::SaveCopy => self.save_as(true),
            Act::Undo => self.undo(false),
            Act::Redo => self.undo(true),
            Act::Node(i, item) => self.node_pick(ctx, i, item),
            Act::Level(l) => self.action(ctx, crate::preflight::Action::Level(l)),
            Act::Report => self.report_window.open_for(&self.session),
            Act::Study => self.open_tab(NodeId::Study),
            Act::WindComfort => self.wind_comfort.open = true,
            Act::Blender => self.blender.open = true,
            Act::DarkTheme => {
                let dark = ctx.theme() == egui::Theme::Dark;
                self.prefs.theme = if dark { crate::theme::Choice::Light } else { crate::theme::Choice::Dark };
                crate::theme::apply(ctx, self.prefs.theme);
            }
            Act::GenerateMesh => {
                let m = self.mesh_target();
                self.command(ctx, Command::GenerateMesh(m));
            }
            Act::ClearMesh => {
                let m = self.mesh_target();
                self.clear_mesh(&m);
            }
            Act::ImportMesh => self.command(ctx, Command::ImportMesh),
            Act::NewAirfoil => self.command(ctx, Command::NewAirfoil),
            Act::Glossary => self.glossary.open = true,
            Act::Guide => self.guide.open_at(""),
            Act::Tutorial(k) => self.guide.open_tutorial(k),
            Act::About => self.about_open = true,
            Act::ReportProblem => self.bug_report.open_new(),
            Act::CheckUpdates => self.update_check.start(ctx, true),
            Act::NewCase => self.ask(Pending::NewCase(Some(0))),
            Act::OpenCase => self.ask(Pending::Open(None)),
            Act::ImportSettings => self.import_settings.start(None),
            Act::StartPage => self.show_start_page(),
            Act::OpenRecent(p) => self.ask(Pending::Open(Some(p))),
            Act::More(panel) => self.show_more(&panel),
            Act::NewDerivedPart(k) => self.new_derived_part(k),
            Act::NewFieldScene(s) => self.new_field_scene(s),
            Act::NewParameter => {
                for c in crate::expr_input::new_parameter(&self.session.case) {
                    self.command(ctx, c);
                }
            }
            Act::Jobs => self.jobs.open = true,
            Act::Units => self.units_window.open = true,
            Act::Advisor => self.advisor.open = true,
            Act::Versions => self.versions.open = true,
            Act::History => self.history.open = true,
            Act::Keys => self.keys_window.open = true,
            Act::Settings => self.settings.open_at(settings::Page::Appearance),
            Act::Compare => self.compare.choose(),
            Act::ReportValues => self.open_tab(NodeId::ReportValues),
            Act::Runs => self.open_tab(NodeId::Runs),
            Act::SplitView => self.split_view(),
            Act::ResetLayout => self.reset_layout(),
            Act::SelectionBack => self.selection_back(),
            Act::SelectionForward => self.selection_forward(),
            Act::SavedStates => self.states.show_folder(None),
            Act::ExportFields => self.export.open_current(&self.session),
            Act::Select(n) => {
                self.reveal = true;
                if n.is_view() {
                    self.open_tab(n);
                } else {
                    self.show_browser();
                    self.command(ctx, Command::Select(n));
                }
            }
            Act::Explain(t) => self.glossary.show_term(t),
        }
    }

    fn import_dialog(&mut self) {
        // the set-up is locked while a run is going (the toolbar's Import part is off then)
        if self.running() {
            self.error("stop the run to import a part");
            return;
        }
        // the files picked, a unit each, in the import dialog (geometry.import)
        let files = &["stl", "STL", "3mf", "3MF", "step", "STEP", "stp", "STP"];
        if let Some(picked) = rfd::FileDialog::new().add_filter("STL, 3MF or STEP files", files).pick_files() {
            self.import_parts.open(picked);
        }
    }

    /// Do what the level picker or the run summary asked for.
    fn action(&mut self, ctx: &egui::Context, a: crate::preflight::Action) {
        if let crate::preflight::Action::Fix(rule, node) = &a {
            self.apply_fix(rule, node);
            return;
        }
        match crate::preflight::command_of(&a) {
            Some((id, params)) => match self.exec(id, params) {
                Ok(r) => {
                    if let Some(c) = r["changed"].as_str() {
                        self.info(format!("fidelity {c}"));
                    }
                }
                Err(e) => self.error(e),
            },
            None => {
                self.preflight = false;
                self.start(ctx);
            }
        }
    }

    fn properties(&mut self, ui: &mut egui::Ui) {
        // several nodes: the settings they share
        if self.selection.len() > 1 {
            self.selection_props(ui);
            return;
        }
        let busy = self.running();
        let n = self.selected.clone();
        match &n {
            NodeId::Displayer(scene, i) => {
                let name = crate::tree::field_scene_of(&self.session.case, scene).and_then(|f| f.displayers.get(*i)).map(|d| d.name.clone()).unwrap_or_else(|| n.label());
                ui.strong(name);
                ui.weak(format!("Displayer of the scene \"{scene}\""));
            }
            _ => {
                ui.strong(n.label());
            }
        }
        if let NodeId::Setup(s) = &n {
            let word = s.word(&self.session.case.setup);
            if word != n.label() {
                ui.weak(word);
            }
        }
        ui.separator();
        self.node_issues(ui, &n);
        if let NodeId::Setup(s) = &n {
            ui.add_enabled_ui(!busy, |ui| self.setup_props(ui, s));
            // the far field, also while a run goes on
            if matches!(s, crate::setuptree::SetupNode::Acoustics) {
                crate::acoustics::results(ui, &self.session);
            }
            return;
        }
        // while a run is going the set-up is locked; stopping criteria, reports, plots and
        // scenes stay editable and take effect in the run
        let live = matches!(n, NodeId::Obj(Kind::Stop | Kind::Report | Kind::Monitor | Kind::Scene | Kind::DerivedPart | Kind::FieldFunction | Kind::Table, _) | NodeId::Displayer(..));
        ui.add_enabled_ui(!busy || live, |ui| match n {
            NodeId::Obj(Kind::Mesh, name) => self.mesh_props(ui, &name),
            NodeId::MeshControl(mesh, name) => self.surface_control_props(ui, &mesh, &name),
            NodeId::MeshZone(mesh, name) => self.zone_props(ui, &mesh, &name),
            NodeId::Obj(Kind::Stop, name) => self.stop_props(ui, &name),
            NodeId::Obj(Kind::Report, name) => self.report_props(ui, &name),
            NodeId::Obj(Kind::Monitor, name) => self.monitor_props(ui, &name),
            NodeId::Obj(Kind::Scene, name) => self.scene_props(ui, &name),
            // a displayer: its scene's editor, with it chosen
            NodeId::Displayer(scene, i) => {
                self.scene_editor.choose(&scene, i);
                self.scene_props(ui, &scene)
            }
            NodeId::Obj(Kind::DerivedPart, name) => self.derived_part_props(ui, &name),
            NodeId::Obj(Kind::Table, name) => self.table_props(ui, &name),
            NodeId::Obj(Kind::FieldFunction, name) => self.field_function_props(ui, &name),
            NodeId::Obj(Kind::Parameter, name) => {
                let asked = crate::expr_input::parameter_props(ui, &self.session.case, &name);
                self.asked(ui, asked);
            }
            NodeId::Solver => self.solver_props(ui),
            NodeId::SolverPart(p) => self.solver_part_props(ui, p),
            NodeId::TunnelPart(name) => self.tunnel_part_props(ui, &name),
            NodeId::PartSurface(part, name) => self.part_surface_props(ui, &part, &name),
            NodeId::Group(folder, group) => {
                if let Some(n) = crate::groupui::props(ui, &self.session.case, &folder, &group) {
                    self.selected = n;
                }
            }
            n => self.fixed_props(ui, n),
        });
    }

    /// Do what a panel asked for: commands keep the selection, a link goes to its node.
    fn asked(&mut self, ui: &egui::Ui, asked: Vec<Command>) {
        let ctx = ui.ctx().clone();
        for c in asked {
            match c {
                Command::Exec(id, p) => self.exec_command(&id, p, false),
                c => {
                    self.reveal |= matches!(c, Command::Select(_));
                    self.command(&ctx, c)
                }
            }
        }
    }

    /// The properties of one of the wind tunnel's parts; its changes run as commands.
    fn tunnel_part_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let asked = crate::partprops::show(ui, &self.session.case, name, &mut self.part_draft, &self.part_surfaces);
        let ctx = ui.ctx().clone();
        for c in asked {
            match c {
                Command::Exec(id, p) => self.exec_command(&id, p, false),
                c => self.command(&ctx, c),
            }
        }
    }

    /// Pick a file for a part: a new part, or the new source of part `part` (its unit as
    /// [`Self::add_part_file`] takes it).
    fn pick_part_file(&mut self, part: Option<String>, design: bool) {
        let dialog = rfd::FileDialog::new();
        // both cases: file dialogs on Linux match the extension's case
        let dialog = if design {
            dialog.add_filter("SolidCraft design", &["sc", "SC"])
        } else {
            dialog.add_filter("STL, 3MF or STEP file", &["stl", "STL", "3mf", "3MF", "step", "STEP", "stp", "STP"])
        };
        if let Some(f) = dialog.pick_file() {
            self.add_part_file(f, part, design);
        }
    }

    /// Add a triangle file, a STEP file or a SolidCraft design as a part (`parts.add`), or give
    /// part `part` another one (`parts.set`). 3MF and STEP files carry their own unit. A part
    /// that had an STL file and is given another keeps its unit; a new STL part, or one that had
    /// another kind of file, is in millimetres when it spans more than 20 of the file's units, as
    /// CAD exports usually do, else in metres (the part's panel changes it).
    fn add_part_file(&mut self, f: PathBuf, part: Option<String>, design: bool) {
        use fluidcraft::parts::{file_has_unit, LengthUnit, PartSource};
        let source = if design {
            serde_json::json!({"type": "parametric", "design": f})
        } else {
            let kept = part.as_ref().and_then(|n| self.session.case.tunnel.parts.iter().find(|p| &p.name == n)).and_then(|p| match &p.source {
                PartSource::Discrete { unit, file, .. } if !file_has_unit(file) => Some(*unit),
                _ => None,
            });
            let unit = kept.unwrap_or_else(|| {
                if file_has_unit(&f) {
                    // not used: the file carries its own unit
                    return LengthUnit::default();
                }
                let small = fluidcraft::stl::read_stl(&f).ok().filter(|t| !t.is_empty()).map(|t| {
                    let (lo, hi) = fluidcraft::geometry::TriMesh::new(t).aabb();
                    (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max) <= 20.0
                });
                if small == Some(true) {
                    LengthUnit::M
                } else {
                    LengthUnit::Mm
                }
            });
            serde_json::json!({"type": "discrete", "file": f, "unit": unit})
        };
        match part {
            None => self.exec_command("parts.add", serde_json::json!({ "source": source }), true),
            Some(name) => self.exec_command("parts.set", serde_json::json!({"name": name, "source": source}), true),
        }
    }

    /// The properties of a setup tree node; its changes run as commands.
    fn setup_props(&mut self, ui: &mut egui::Ui, s: &crate::setuptree::SetupNode) {
        let loaded = match (&self.part_path, self.part_size, &self.part) {
            (Some(p), Some(size), Some(v)) => Some((p.as_path(), size, v.triangle_count())),
            _ => None,
        };
        let asked = crate::setupprops::show(ui, &self.session.case, loaded, s);
        for e in asked.errors {
            self.error(e);
        }
        if let Some(h) = asked.hovered {
            self.panel_hover = Some(crate::pick::Highlight::of_surfaces(&h));
        }
        let ctx = ui.ctx().clone();
        for c in asked.commands {
            match c {
                Command::Exec(id, p) => self.exec_command(&id, p, false),
                c => {
                    // a link in the properties goes to another node: show it in the tree
                    self.reveal |= matches!(c, Command::Select(_));
                    self.command(&ctx, c)
                }
            }
        }
    }

    /// The wind tunnel's one STL part: its file, its unit (through case.set), its size and
    /// triangles. The tunnel's fluid, physics and region are setup nodes with their own panels.
    fn fixed_props(&mut self, ui: &mut egui::Ui, n: NodeId) {
        if n != NodeId::Part {
            return;
        }
        let mut scale = None;
        let row = |ui: &mut egui::Ui, k: &str, v: String| {
            field(ui, k);
            ui.label(v);
            ui.end_row();
        };
        grid(ui, &mut |ui| {
            let name = self.session.case.tunnel.stl.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "(none)".into());
            row(ui, "File", name);
            field(ui, "Units");
            let now = self.session.case.tunnel.scale;
            let cur = UNITS.iter().find(|u| u.1 == now).map(|u| u.0).unwrap_or("custom");
            egui::ComboBox::from_id_salt("units").selected_text(cur).show_ui(ui, |ui| {
                for (nm, s) in UNITS {
                    if ui.selectable_label(now == s, nm).clicked() && now != s {
                        scale = Some(s);
                    }
                }
            });
            ui.end_row();
            if let (Some(sz), Some(v)) = (self.part_size, &self.part) {
                row(ui, "Size", crate::quantity::sides(sz.map(|v| v * now)));
                row(ui, "Triangles", v.triangle_count().to_string());
            }
        });
        if let Some(s) = scale {
            self.exec_command("case.set", serde_json::json!({ "scale": s }), false);
        }
        // where it sits: placed, it becomes a part of its own (Geometry > Parts)
        if !self.session.case.tunnel.stl.as_os_str().is_empty() {
            ui.add_space(6.0);
            ui.strong("Placement");
            match fluidcraft_api::commands::stl_part_placeable(&self.session.case) {
                Ok(()) => {
                    let name = fluidcraft_api::commands::stl_part_name_of(&self.session.case);
                    for c in crate::partprops::file_part_placement(ui, &name) {
                        match c {
                            Command::Exec(id, p) => self.exec_command(&id, p, false),
                            c => {
                                let ctx = ui.ctx().clone();
                                self.command(&ctx, c)
                            }
                        }
                    }
                }
                Err(why) => {
                    ui.weak(why);
                }
            }
        }
    }

    /// Hand the turbulence model of the run's physics back to FluidCraft's automatic choice.
    fn auto_turbulence(&mut self) {
        let Some(name) = run_physics(&self.session.case).map(|c| c.name.clone()) else {
            return;
        };
        match self.exec("value.reset", serde_json::json!({"node": format!("physics/{name}"), "field": "turbulence_choice"})) {
            Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
            Err(e) => self.error(e),
        }
    }

    /// Apply a turbulence model picked for a finite-volume case (through solver.set, which gives
    /// the physics the same model) and a wall treatment (through physics.set). The node being
    /// edited stays selected.
    fn apply_rans(&mut self, model: Option<RansModel>, wall: Option<WallTreatment>) {
        if let (Some(m), SolverMethod::FvRans { time, .. }) = (model, self.session.case.solver.method.clone()) {
            let here = self.selected.clone();
            self.edit(Edit::SetSolver { method: SolverMethod::FvRans { time, turbulence: m } });
            self.selected = here;
        }
        if let (Some(w), Some(name)) = (wall, run_physics(&self.session.case).map(|c| c.name.clone())) {
            self.exec_command("physics.set", serde_json::json!({ "name": name, "wall_treatment": w.id() }), false);
        }
    }

    fn mesh_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(i) = self.session.case.meshes.find(name) else {
            return;
        };
        let used = self.session.case.solver.mesh == name;
        let fits = self.session.case.meshes.get(i).unwrap().kind.fits(&self.session.case.solver.method);
        let stats = match self.session.case.meshes.get(i).unwrap().kind {
            MeshKind::Lattice { cells } => self.lattice(cells),
            _ => None,
        };
        let mut use_it = false;
        // the automated mesh's plan (not for a lifeboat drop, which meshes from its sea plan)
        let key = self.mesh_key(name);
        let key_text = key.as_ref().map(|k| format!("{k:?}")).unwrap_or_default();
        let plan = match &key {
            Some(MeshKey::Auto { .. }) => Some(self.automesh.plan(&key_text, &self.session.case, name)),
            _ => None,
        };
        let opts = self.session.case.tunnel_opts();
        let generated = self.session.case.meshes.get(i).unwrap().generated.clone();
        let status = self.mesh_status.get(name).cloned();
        let mut value_changes: Vec<crate::automesh::Change> = vec![];
        // the sizes that may follow parameters (ƒx), and what binds or lets them go
        let (mesh_fx, mut mesh_binds) = (crate::automesh::fx_of(&self.session.case, name), vec![]);
        let mut new_control = false;
        let mut new_zone = false;
        grid(ui, &mut |ui| {
            let m = self.session.case.meshes.get_mut(i).unwrap();
            field(ui, "Type");
            ui.label(m.kind.describe());
            ui.end_row();
            field(ui, "Used by the solver");
            if used {
                ui.label("yes");
            } else if fits {
                use_it = ui.button("Use for the solver").clicked();
            } else {
                ui.weak("no (does not suit the current solver)");
            }
            ui.end_row();
            crate::meshstatus::generated_rows(ui, generated.as_ref(), status.as_ref());
            match &mut m.kind {
                MeshKind::Lattice { cells } => {
                    field(ui, "Cells across part");
                    ui.add(egui::Slider::new(cells, 8..=256).logarithmic(true));
                    ui.end_row();
                    if let Some(grids) = &stats {
                        let (nc, dims) = (level_cells(grids).0, grids[0].dims());
                        field(ui, "Cell size");
                        ui.label(crate::quantity::told(grids[grids.len() - 1].dx, "m"));
                        ui.end_row();
                        field(ui, if grids.len() > 1 { "Coarsest grid" } else { "Grid" });
                        ui.label(format!("{} × {} × {}", dims[0], dims[1], dims[2]));
                        ui.end_row();
                        field(ui, "Cells");
                        ui.label(format!("{:.2} M", nc as f64 / 1e6));
                        ui.end_row();
                        let col = match self.session.case.solver.method {
                            SolverMethod::Lbm { collision, .. } => collision,
                            _ => Collision::Trt,
                        };
                        let gb = nc as f64 * bytes_per_cell(col, opts.precision) as f64 / 1e9;
                        field(ui, "Memory");
                        let c = if gb > 10.0 { Color32::from_rgb(210, 100, 40) } else { ui.visuals().text_color() };
                        ui.colored_label(c, format!("{gb:.2} GB"));
                        ui.end_row();
                    }
                    let r = &mut self.session.case.tunnel.refinement;
                    field(ui, "Local refinement");
                    egui::ComboBox::from_id_salt("refine_mode")
                        .selected_text(match r.mode {
                            RefineMode::Off => "Off: one uniform grid",
                            RefineMode::Auto => "Auto",
                            RefineMode::Fixed => "Fixed levels",
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut r.mode, RefineMode::Off, "Off: the part's cell size everywhere");
                            ui.selectable_value(&mut r.mode, RefineMode::Auto, "Auto: coarse far field, finer boxes around the part and wake");
                            ui.selectable_value(&mut r.mode, RefineMode::Fixed, "Fixed levels: choose how many");
                        });
                    ui.end_row();
                    if r.mode == RefineMode::Fixed {
                        field(ui, "Levels");
                        ui.add(egui::Slider::new(&mut r.levels, 1..=4)).on_hover_text("each level halves the cell size and the time step");
                        ui.end_row();
                    }
                    if r.mode != RefineMode::Off {
                        field(ui, "Room round the part");
                        ui.add(egui::Slider::new(&mut r.margin, 0.05..=3.0).suffix(" part lengths"))
                            .on_hover_text("how far the finest box reaches round the part, at least eight of its cells; each coarser box reaches twice as far");
                        ui.end_row();
                        field(ui, "Wake length");
                        ui.add(egui::Slider::new(&mut r.wake, 0.0..=6.0).suffix(" part lengths along +X")).on_hover_text("how far the finest box reaches past the part along +X (the flow direction); each coarser box reaches twice as far");
                        ui.end_row();
                        field(ui, "Follow the flow");
                        ui.checkbox(&mut r.dynamic, "move the boxes to where the flow needs them")
                            .on_hover_text("the boxes are checked while the flow runs and moved and resized to cover the cells where the criterion is above the threshold; Wake length is where they start");
                        ui.end_row();
                        if r.dynamic {
                            field(ui, "Criterion");
                            egui::ComboBox::from_id_salt("refine_criterion")
                                .selected_text(match r.criterion {
                                    Criterion::Vorticity => "Vorticity",
                                    Criterion::VelocityGradient => "Velocity gradient",
                                })
                                .show_ui(ui, |ui| {
                                    ui.selectable_value(&mut r.criterion, Criterion::Vorticity, "Vorticity: wakes, vortices and boundary layers");
                                    ui.selectable_value(&mut r.criterion, Criterion::VelocityGradient, "Velocity gradient: also shear layers and stagnation regions");
                                });
                            ui.end_row();
                            field(ui, "Threshold");
                            ui.add(egui::Slider::new(&mut r.threshold, 0.005..=1.0).logarithmic(true))
                                .on_hover_text("refine while the criterion × cell size / free-stream speed is above this; lower refines more of the flow (default 0.05)");
                            ui.end_row();
                            field(ui, "Check every");
                            ui.add(egui::Slider::new(&mut r.interval, 0.01..=1.0).logarithmic(true).suffix(" flow-throughs"));
                            ui.end_row();
                            field(ui, "Max cells");
                            ui.add(egui::DragValue::new(&mut r.max_cells_m).range(0.0..=2000.0).speed(1.0).suffix(" M"))
                                .on_hover_text("most cells all levels may hold together; 0 = no limit. The threshold is raised when the flow asks for more");
                            ui.end_row();
                        }
                        let o = TunnelOpts { cells: *cells, refinement: r.clone(), ..opts.clone() };
                        if let Some(sz) = self.part_size {
                            match level_grids(sz.map(|v| v * o.scale), &o) {
                                Ok(g) => {
                                    let (n, _) = level_cells(&g);
                                    let uniform = g[0].n() as f64 * 8f64.powi(g.len() as i32 - 1);
                                    field(ui, "With refinement");
                                    ui.label(format!(
                                        "{} levels, coarsest {}, {:.2} M cells in all ({:.0}× fewer)",
                                        g.len(),
                                        crate::quantity::told(g[0].dx, "m"),
                                        n as f64 / 1e6,
                                        uniform / n as f64
                                    ));
                                    ui.end_row();
                                }
                                Err(e) => {
                                    field(ui, "With refinement");
                                    ui.colored_label(Color32::from_rgb(210, 100, 40), e);
                                    ui.end_row();
                                }
                            }
                        }
                    }
                }
                MeshKind::Polyhedral { source } => {
                    match source {
                        PolySource::Block { cells } => {
                            field(ui, "Cells in X, Y, Z");
                            in_row(ui, |ui| {
                                for c in cells.iter_mut() {
                                    ui.add(egui::DragValue::new(c).range(1..=2048));
                                }
                            });
                            ui.end_row();
                            field(ui, "Cells");
                            ui.label(format!("{:.2} M", cells.iter().product::<usize>() as f64 / 1e6));
                            ui.end_row();
                        }
                        PolySource::File { path, unit, thickness_2d, .. } => {
                            // each change through value.set on the mesh's node
                            field(ui, "File");
                            in_row(ui, |ui| {
                                ui.label(path.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default()).on_hover_text(path.display().to_string());
                                if ui.small_button("Browse…").on_hover_text("Read the mesh from another file").clicked() {
                                    if let Some(p) = pick_mesh_file() {
                                        value_changes.push(("file", Some(serde_json::json!(p))));
                                    }
                                }
                            });
                            ui.end_row();
                            field(ui, "Mesh unit").on_hover_text("The unit the mesh was made in: its coordinates are multiplied to give metres");
                            if let Some(u) = crate::partprops::unit_buttons(ui, *unit) {
                                value_changes.push(("unit", Some(serde_json::json!(u.label()))));
                            }
                            ui.end_row();
                            if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("msh")) {
                                field(ui, "2D thickness");
                                in_row(ui, |ui| {
                                    use crate::quantity::{Num, Range, Typed};
                                    let t = thickness_2d.unwrap_or(fluidcraft::case::THICKNESS_2D);
                                    let id = egui::Id::unique(("mesh thickness 2d", name));
                                    let auto = thickness_2d.is_none();
                                    let typed = Num::new(id, Some(t), "mm", fluidcraft_case::units::Dim::LENGTH).range(Range::above(0.0)).width(70.0).drag(0.0).source(auto).show(ui).typed;
                                    let tip = format!(
                                        "How thick a 2D mesh is made along Z: one cell, with empty front and back faces (automatic: {}). A 3D mesh does not use it.",
                                        fluidcraft_api::automesh::length(fluidcraft::case::THICKNESS_2D)
                                    );
                                    match crate::quantity::source(ui, auto, &tip).or(typed) {
                                        Some(Typed::Value(v)) => value_changes.push(("thickness_2d", Some(serde_json::json!(v)))),
                                        Some(Typed::Keep) => value_changes.push(("thickness_2d", Some(serde_json::json!(t)))),
                                        Some(Typed::Reset) => value_changes.push(("thickness_2d", None)),
                                        _ => {}
                                    }
                                });
                                ui.end_row();
                            }
                        }
                        PolySource::Automated { zones, controls, .. } => match &plan {
                            Some(p) => {
                                let mut more = self.prefs.more_is_open(crate::automesh::PANEL);
                                crate::automesh::value_rows(ui, name, p, &mesh_fx, &mut more, &mut value_changes, &mut mesh_binds);
                                self.prefs.set_more(crate::automesh::PANEL, more);
                                new_zone = crate::automesh::zones_row(ui, zones, p);
                                new_control = crate::automesh::controls_row(ui, &controls.surfaces);
                            }
                            // a lifeboat drop meshes from its region's sea plan
                            None => {
                                field(ui, "Sizes");
                                ui.weak("from the region's sea mesh plan (select the region to change them)");
                                ui.end_row();
                            }
                        },
                    }
                }
            }
        });
        // an imported mesh's surfaces and the boundaries that take them
        let mut asks = vec![];
        if let Some(MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } }) = self.session.case.meshes.get(i).map(|m| &m.kind) {
            crate::meshimport::surface_table(ui, &self.session.case, name, surfaces, &mut asks);
        }
        for a in asks {
            match a {
                crate::meshimport::SurfaceAsk::Exec(id, p) => self.exec_command(id, p, false),
                crate::meshimport::SurfaceAsk::Select(path) => {
                    if let Some(n) = crate::setuptree::node_of(&self.session.case, &path).filter(|n| n.exists(&self.session.case)) {
                        self.selected = n;
                        self.reveal = true;
                    }
                }
            }
        }
        let mut check = false;
        if self.mesh_checks.has(name) {
            check = self.mesh_checks.section(ui, name, &key_text, self.can_mesh(name));
        } else {
            match &generated {
                Some(g) => crate::meshstatus::quality(ui, g, self.session.case.meshes.get(i).is_some_and(|m| m.to_look_at().is_empty())),
                None => {
                    if let Some(p) = &plan {
                        crate::automesh::report_ui(ui, p);
                    }
                }
            }
        }
        let polyhedral = matches!(self.session.case.meshes.get(i).map(|m| &m.kind), Some(MeshKind::Polyhedral { .. }));
        in_row(ui, |ui| {
            let checking = self.mesh_checks.running() == Some(name);
            let tip = "Every quality check of the mesh a run would use, with the limit it is judged by";
            if key.is_some() && !self.mesh_checks.has(name) && ui.add_enabled(self.can_mesh(name) && !checking, egui::Button::new("Check mesh")).on_hover_text(tip).clicked() {
                check = true;
            }
            if checking && !self.mesh_checks.has(name) {
                ui.spinner();
                ui.weak("checking…");
            }
            let label = if polyhedral { "Generate mesh" } else { "Show the lattice" };
            let tip = if polyhedral { "Make the mesh now, keep it with the case so runs use it, and show it" } else { "Lay out the lattice now and show it" };
            if key.is_some() && ui.add_enabled(self.can_mesh(name), egui::Button::new(label)).on_hover_text(tip).clicked() {
                self.generate_mesh(ui.ctx(), name);
            }
            if generated.is_some() && ui.button("Clear generated mesh").on_hover_text("Forget the generated mesh: the next run meshes first (Ctrl+Z brings it back)").clicked() {
                self.clear_mesh(name);
            }
        });
        if check {
            self.check_mesh(ui.ctx(), name);
        }
        if use_it {
            self.edit(Edit::UseMesh { mesh: name.to_string() });
        }
        // a size typed or handed back: value.set or value.reset on the mesh's node
        for (field, v) in value_changes {
            let node = format!("meshes/{name}");
            let r = match v {
                Some(v) => self.exec("value.set", serde_json::json!({"node": node, "field": field, "value": v})),
                None => self.exec("value.reset", serde_json::json!({"node": node, "field": field})),
            };
            match r {
                Ok(r) => {
                    for n in r["notes"].as_array().into_iter().flatten().filter_map(|n| n.as_str()) {
                        self.info(upper_first(n));
                    }
                }
                Err(e) => self.error(upper_first(&e)),
            }
        }
        self.asked(ui, mesh_binds);
        if new_control && !self.running() {
            self.exec_command("mesh.control.add", serde_json::json!({"mesh": name}), true);
        }
        if new_zone && !self.running() {
            self.exec_command("mesh.zone.add", serde_json::json!({"mesh": name}), true);
        }
    }

    /// A refinement zone of an automated mesh: its shape, place and cell size, each change
    /// through `mesh.zone.set`. Selected, it is drawn in the geometry and mesh scenes.
    fn zone_props(&mut self, ui: &mut egui::Ui, mesh: &str, name: &str) {
        let Some(z) = crate::tree::zones_of(&self.session.case, mesh).and_then(|l| l.iter().find(|z| z.name == name)).cloned() else {
            return;
        };
        let key = self.mesh_key(mesh);
        let key_text = key.as_ref().map(|k| format!("{k:?}")).unwrap_or_default();
        let plan = self.automesh.plan(&key_text, &self.session.case, mesh);
        let running = self.running();
        ui.label(format!("A refinement zone of {mesh}: the cells inside are the base size halved until they are at most the size set here."));
        let mut sets = vec![];
        ui.add_enabled_ui(!running, |ui| grid(ui, &mut |ui| crate::automesh::zone_rows(ui, mesh, &z, &plan, &mut sets)));
        if running {
            ui.weak("Stop the run to change the set-up.");
        }
        for mut p in sets {
            p["mesh"] = serde_json::json!(mesh);
            p["name"] = serde_json::json!(name);
            self.exec_command("mesh.zone.set", p, true);
        }
    }

    /// What the 3D views draw see-through of the node picked in the tree, with the mesh it
    /// belongs to, in metres: an automated mesh's wake refinement, a refinement zone, or a
    /// physics zone with the edges of the region's others (for the mesh scenes: the geometry
    /// scene draws every zone itself).
    fn picked_preview(&self) -> Option<(String, crate::viewport::Preview)> {
        match &self.selected {
            NodeId::Obj(Kind::Mesh, m) | NodeId::MeshControl(m, _) => Some((m.clone(), self.automesh.preview(m)?)),
            NodeId::MeshZone(m, z) => {
                let zone = crate::tree::zones_of(&self.session.case, m)?.iter().find(|x| &x.name == z)?;
                Some((m.clone(), crate::viewport::Preview::shape(&zone.shape)))
            }
            NodeId::Setup(crate::setuptree::SetupNode::Zone(r, z)) => {
                let zones = &self.session.case.setup.regions.by_name(r)?.zones;
                let mut v = crate::viewport::Preview::shape(&zones.by_name(z)?.shape);
                for other in zones.iter().filter(|o| o.name != *z) {
                    v.lines.extend(crate::viewport::Preview::shape(&other.shape).lines);
                }
                Some((self.session.case.solver.mesh.clone(), v))
            }
            // a part's feature curves, and the picked surface see-through: for the Geometry view only
            NodeId::TunnelPart(p) => Some((String::new(), self.part_view(p, None)?)),
            NodeId::PartSurface(p, s) => Some((String::new(), self.part_view(p, Some(s))?)),
            _ => None,
        }
    }

    /// Part `part`'s feature curves as lines, with surface `surface`'s triangles see-through, in
    /// metres. Made once for the part, its angle and surface as they are.
    fn part_view(&self, part: &str, surface: Option<&str>) -> Option<crate::viewport::Preview> {
        let parts = self.session.case.parts_in_lab();
        let p = parts.iter().find(|p| p.name == part)?;
        let key = format!("{}|{surface:?}", serde_json::to_string(p).ok()?);
        if let Some((k, v)) = self.feature_view.borrow().as_ref() {
            if *k == key {
                return Some(v.clone());
            }
        }
        let made = p.surface(Path::new(".")).ok()?;
        let mut v = crate::viewport::Preview::default();
        for c in fluidcraft::surfaceops::feature_curves(&made, p.feature_angle.value) {
            v.lines.extend(c.windows(2).map(|w| [w[0], w[1]]));
        }
        if let Some(s) = surface {
            let g = made.groups.iter().position(|g| *g == format!("{part}/{s}"))?;
            let of: Vec<&[[f64; 3]; 3]> = made.tris.iter().zip(&made.tri_group).filter(|(_, tg)| **tg as usize == g).map(|(t, _)| t).collect();
            let step = of.len().div_ceil(30_000).max(1);
            v.tris = of.into_iter().step_by(step).copied().collect();
        }
        *self.feature_view.borrow_mut() = Some((key, v.clone()));
        Some(v)
    }

    /// The panel of a part's surface: rename, split by angle with a Preview, split apart, combine.
    fn part_surface_props(&mut self, ui: &mut egui::Ui, part: &str, surface: &str) {
        let busy = self.running();
        let asked = crate::partsurface::show(ui, &self.session.case, part, surface, &mut self.part_surface_draft, busy);
        for a in asked {
            match a {
                crate::partsurface::Ask::Exec(id, p) => self.exec_command(id, p, true),
                crate::partsurface::Ask::Preview { part, surface, angle } => {
                    let r = self.exec("part.surface.preview", serde_json::json!({"part": part, "surface": surface, "angle_deg": angle}));
                    match r {
                        Ok(r) => self.part_surface_draft.set_preview(angle, r["pieces"].as_u64().map(|n| n as usize)),
                        Err(e) => self.error(format!("part.surface.preview: {e}")),
                    }
                }
            }
        }
    }

    /// A surface control of an automated mesh: the surfaces it covers, their cell size and prism
    /// layers, each change through `mesh.control.set`.
    fn surface_control_props(&mut self, ui: &mut egui::Ui, mesh: &str, name: &str) {
        let Some(c) = crate::tree::surface_controls_of(&self.session.case, mesh).and_then(|l| l.iter().find(|c| c.name == name)).cloned() else {
            return;
        };
        let key = self.mesh_key(mesh);
        let key_text = key.as_ref().map(|k| format!("{k:?}")).unwrap_or_default();
        let plan = self.automesh.plan(&key_text, &self.session.case, mesh);
        let running = self.running();
        ui.label(format!("A surface control of {mesh}: its surfaces get the cell size and prism layers set here; the others keep the mesh's."));
        let mut sets = vec![];
        ui.add_enabled_ui(!running, |ui| grid(ui, &mut |ui| crate::automesh::control_rows(ui, mesh, &c, &plan, &mut sets)));
        if running {
            ui.weak("Stop the run to change the set-up.");
        }
        for mut p in sets {
            p["mesh"] = serde_json::json!(mesh);
            p["name"] = serde_json::json!(name);
            self.exec_command("mesh.control.set", p, true);
        }
    }

    /// Run on the GPU (`true`) or the CPU: the solver's Device value, set as an agent would.
    fn set_device(&mut self, gpu: Option<bool>) {
        let result = match gpu {
            Some(g) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": "device", "value": if g { "gpu" } else { "cpu" }})),
            // the finite-volume solver's automatic device
            None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": "device"})),
        };
        match result {
            Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
            Err(e) => self.error(e),
        }
    }

    /// The finite-volume numerics of the solver (or of one child of it) as rows, set through
    /// `value.set` and `value.reset`.
    fn numerics_rows(&mut self, ui: &mut egui::Ui, part: Option<fluidcraft_case::numerics::SolverPart>) {
        // the finite-volume numerics, optional values (value.set / value.reset on the solver);
        // none for the solvers that keep their own
        let all: Vec<serde_json::Value> = fluidcraft_api::values::solver_rows(&self.session.case, false)
            .into_iter()
            .filter(|r| fluidcraft_case::numerics::FIELDS.contains(&r["field"].as_str().unwrap_or("")))
            .filter(|r| part.is_none_or(|p| p.fields().contains(&r["field"].as_str().unwrap_or(""))))
            .collect();
        let (expert_rows, rows): (Vec<_>, Vec<_>) = all.into_iter().partition(|r| fluidcraft_case::numerics::LINEAR_FIELDS.contains(&r["field"].as_str().unwrap_or("")));
        let transient = self.session.case.numerics_shape().transient;
        let running = self.running();
        let picked = if rows.is_empty() { None } else { crate::solution::numerics(ui, transient, running, &rows, &mut self.solution) };
        let picked_expert = if expert_rows.is_empty() { None } else { crate::solution::expert(ui, transient, running, &expert_rows, &mut self.solution) };
        let picked = picked.or(picked_expert);
        if let Some((field, v)) = picked {
            let r = match v {
                Some(v) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": field, "value": v})),
                None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": field})),
            };
            match r {
                // and when the run takes it, if one goes or waits with its solution
                Ok(v) => match v["takes_effect"].as_str() {
                    Some(when) => self.info(format!("{} {}.", v["explain"].as_str().unwrap_or(""), upper_first(when))),
                    None => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                },
                Err(e) => self.error(e),
            }
        }
    }

    /// A child of the solver in the tree: the numerics of its time stepping, flow, turbulence or
    /// energy.
    fn solver_part_props(&mut self, ui: &mut egui::Ui, part: fluidcraft_case::numerics::SolverPart) {
        if !self.session.case.solver_parts().contains(&part) {
            ui.weak("The run does not use this part of the solver.");
            return;
        }
        ui.label(RichText::new(fluidcraft_api::glossary::lookup(part.word()).map_or(String::new(), |t| t.plain.to_string())).weak());
        self.solve_checkbox(ui, part);
        self.numerics_rows(ui, Some(part));
    }

    /// The Solve check box of the flow, turbulence or energy: unticked, the run leaves the
    /// equation unsolved (Freeze), through `value.set` on the solver's `frozen`.
    fn solve_checkbox(&mut self, ui: &mut egui::Ui, part: fluidcraft_case::numerics::SolverPart) {
        use fluidcraft_case::numerics::Equation;
        let Some(eq) = Equation::ALL.into_iter().find(|e| e.part() == part) else { return };
        let numerics = &self.session.case.solver.numerics;
        let mut solve = !numerics.is_frozen(eq);
        let tip = "Untick to freeze this equation: it is not solved and its fields stay as they are while the others go on, for example the energy converged on a frozen flow (STAR-CCM+: Freeze Flow; Fluent: Equations). One equation has to stay solved.";
        if ui.checkbox(&mut solve, "Solve").on_hover_text(tip).changed() {
            let mut frozen: Vec<&str> = Equation::ALL.into_iter().filter(|e| *e != eq && numerics.is_frozen(*e)).map(Equation::id).collect();
            if !solve {
                frozen.push(eq.id());
            }
            let r = if frozen.is_empty() {
                self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": "frozen"}))
            } else {
                self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": "frozen", "value": frozen}))
            };
            match r {
                Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                Err(e) => self.error(e),
            }
        }
    }

    fn solver_props(&mut self, ui: &mut egui::Ui) {
        let mut device_pick: Option<Option<bool>> = None;
        let mut threads_pick: Option<(String, Option<serde_json::Value>)> = None;
        let threads_row = fluidcraft_api::values::solver_rows(&self.session.case, false).into_iter().find(|r| r["field"] == "threads");
        let mut set = None;
        let mut use_mesh = None;
        let mut precision_pick: Option<Option<Precision>> = None;
        let mut pressure_pick: Option<Option<fluidcraft::linear_solver::LinearSolver>> = None;
        let mut autosave_pick: Option<fluidcraft_case::restart::AutosaveSettings> = None;
        let mut save_fields_pick: Option<fluidcraft_case::results::SaveFieldsSettings> = None;
        // the wall treatment of the physics the run uses (the solver's model follows that physics)
        let wall = run_physics(&self.session.case).map(|c| c.wall_treatment);
        let mut wall_pick: Option<WallTreatment> = None;
        let turbulence_choice = run_physics(&self.session.case).and_then(|c| c.turbulence_choice.clone());
        let mut make_auto = false;
        // the density-based solver's flow, inviscid, laminar or k-ω SST: the physics' model
        let flow_now = run_physics(&self.session.case).map(|c| c.turbulence);
        let mut flow_pick: Option<Turbulence> = None;
        grid(ui, &mut |ui| {
            field(ui, "Solver");
            egui::ComboBox::from_id_salt("solver").width(room(ui).min(260.0)).selected_text(crate::tree::solver_label(&self.session.case.solver.method)).show_ui(ui, |ui| {
                for (t, m) in solver_choices(&self.session.case) {
                    if ui.selectable_label(self.session.case.solver.method == m, t).clicked() {
                        set = Some(m);
                    }
                }
            });
            ui.end_row();
            field(ui, "Mesh");
            egui::ComboBox::from_id_salt("solver_mesh").selected_text(self.session.case.solver.mesh.clone()).show_ui(ui, |ui| {
                for m in self.session.case.meshes.iter() {
                    let fits = m.kind.fits(&self.session.case.solver.method);
                    if ui.add_enabled(fits, egui::Button::selectable(self.session.case.solver.mesh == m.name, &m.name)).clicked() {
                        use_mesh = Some(m.name.clone());
                    }
                }
            });
            ui.end_row();
            match &mut self.session.case.solver.method {
                SolverMethod::Lbm { collision, gpu } => {
                    // the model is picked automatically; the choice sits under Details
                    let choice = self.session.case.solver.collision_choice.clone();
                    let auto = choice.as_ref().is_none_or(|c| c.is_auto());
                    field(ui, "Accuracy model").on_hover_text("How the solver models the flow inside each cell (collision model). FluidCraft picks it from the Reynolds number. (STAR-CCM+ / Fluent: solver scheme)");
                    let text = format!("{}{}", if *collision == Collision::Cumulant { "High-Reynolds" } else { "Standard" }, if auto { "  (automatic)" } else { "  (your choice)" });
                    let why = choice.as_ref().map(fluidcraft::preflight::explain_collision).unwrap_or_default();
                    ui.label(text).on_hover_text(why);
                    ui.end_row();
                    field(ui, "Device").on_hover_text("GPU when one is found, or the CPU (STAR-CCM+: GPGPU usage; Fluent: Native GPU Solver)");
                    in_row(ui, |ui| {
                        let mut g = *gpu;
                        ui.selectable_value(&mut g, true, "GPU");
                        ui.selectable_value(&mut g, false, "CPU");
                        if g != *gpu {
                            device_pick = Some(Some(g));
                        }
                    });
                    ui.end_row();
                }
                SolverMethod::FvRans { time, turbulence } => {
                    // a change goes through solver.set, which gives the physics the same model
                    let (mut t, mut m) = (*time, *turbulence);
                    field(ui, "Time");
                    in_row(ui, |ui| {
                        ui.selectable_value(&mut t, TimeScheme::Steady, "Steady (SIMPLEC)");
                        ui.selectable_value(&mut t, TimeScheme::Transient, "Transient (PIMPLE)");
                    });
                    ui.end_row();
                    let (pm, pw) = rans_rows(ui, m, wall);
                    make_auto = turbulence_choice_row(ui, turbulence_choice.as_ref());
                    m = pm.unwrap_or(m);
                    wall_pick = pw;
                    if (t, m) != (*time, *turbulence) {
                        set = Some(SolverMethod::FvRans { time: t, turbulence: m });
                    }
                    device_row(ui, self.session.case.solver.numerics.device, &mut device_pick);
                }
                SolverMethod::FvDensity { flux, time } => {
                    field(ui, "Time").on_hover_text("Steady: iterations with local time steps to a steady state. Transient: time-accurate steps of the physics' time step (the solver sub-cycles at its stable time step).");
                    let mut t = *time;
                    in_row(ui, |ui| {
                        ui.selectable_value(&mut t, TimeScheme::Steady, "Steady");
                        ui.selectable_value(&mut t, TimeScheme::Transient, "Transient");
                    });
                    ui.end_row();
                    let now = flow_now;
                    field(ui, "Flow").on_hover_text("Inviscid: no viscosity (the Euler equations), walls slip and forces are pressure forces. Laminar: viscosity and heat conduction (Navier–Stokes), walls hold the gas and take a temperature or a heat flux, and forces add friction; the boundary layers need prism layers. k-ω SST: turbulent flow, resolved to the wall (no wall functions): the first cell at y+ of about 1, so prism layers or a graded wall mesh. (STAR-CCM+: Inviscid / Laminar / SST K-Omega; Fluent: Viscous model)");
                    in_row(ui, |ui| {
                        for (t, text) in [(Turbulence::Inviscid, "Inviscid (Euler)"), (Turbulence::Laminar, "Laminar (Navier–Stokes)"), (Turbulence::KOmegaSst, "k-ω SST (Navier–Stokes)")] {
                            if ui.selectable_label(now == Some(t), text).clicked() && now != Some(t) {
                                flow_pick = Some(t);
                            }
                        }
                    });
                    ui.end_row();
                    let mut f = *flux;
                    field(ui, "Flux").on_hover_text("How the solver computes the flow between cells, which is how it captures shocks. (STAR-CCM+: Coupled flow, flux scheme)");
                    egui::ComboBox::from_id_salt("gas_flux").selected_text(f.label()).show_ui(ui, |ui| {
                        for g in fluidcraft::case::GasFlux::ALL {
                            ui.selectable_value(&mut f, g, g.label());
                        }
                    });
                    ui.end_row();
                    device_row(ui, self.session.case.solver.numerics.device, &mut device_pick);
                    if f != *flux || t != *time {
                        set = Some(SolverMethod::FvDensity { flux: f, time: t });
                    }
                }
            }
            precision_row(ui, &self.session.case.solver, &mut precision_pick);
            pressure_solver_row(ui, &self.session.case, &mut pressure_pick);
            if let Some(r) = &threads_row {
                threads_pick = crate::solution::threads_row(ui, r);
            }
            save_fields_pick = save_fields_row(ui, self.session.case.solver.save_fields(), self.session.case.solver.method.run_kind() == RunKind::Steady);
            autosave_pick = autosave_row(ui, self.session.case.solver.autosave());
            if let Some(r) = &self.run {
                field(ui, "Running on");
                ui.label(r.device.clone());
                ui.end_row();
            }
        });
        if let SolverMethod::Lbm { collision, .. } = self.session.case.solver.method {
            let choice = self.session.case.solver.collision_choice.clone();
            let auto = choice.as_ref().is_none_or(|c| c.is_auto());
            let mut pick: Option<Option<Collision>> = None;
            egui::CollapsingHeader::new("Details").id_salt("solver_details").show(ui, |ui| {
                if let Some(c) = &choice {
                    ui.label(RichText::new(fluidcraft::preflight::explain_collision(c)).weak());
                }
                grid(ui, &mut |ui| {
                    field(ui, "Collision model").on_hover_text("TRT (two-relaxation-time, D3Q19 velocity set) or cumulant (D3Q27). (STAR-CCM+ LBM: collision operator)");
                    in_row(ui, |ui| {
                        if ui.selectable_label(auto, "Automatic").on_hover_text("Cumulant above Reynolds number 10 000, else TRT").clicked() && !auto {
                            pick = Some(None);
                        }
                        if ui.selectable_label(!auto && collision == Collision::Trt, "TRT (D3Q19)").on_hover_text("Cheaper; validated for laminar flow").clicked() {
                            pick = Some(Some(Collision::Trt));
                        }
                        if ui.selectable_label(!auto && collision == Collision::Cumulant, "Cumulant (D3Q27)").on_hover_text("Stable at high Reynolds numbers, but turbulent flow is not validated yet; about twice the memory and time").clicked() {
                            pick = Some(Some(Collision::Cumulant));
                        }
                    });
                    ui.end_row();
                });
            });
            if let Some(p) = pick {
                let r = match p {
                    Some(c) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": "collision", "value": if c == Collision::Trt { "trt" } else { "cumulant" }})),
                    None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": "collision"})),
                };
                match r {
                    Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                    Err(e) => self.error(e),
                }
            }
        }
        self.numerics_rows(ui, None);
        if let Some(g) = device_pick {
            self.set_device(g);
        }
        if let Some((field, v)) = threads_pick {
            let r = match v {
                Some(v) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": field, "value": v})),
                None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": field})),
            };
            match r {
                Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                Err(e) => self.error(e),
            }
        }
        let amg_pick = pressure_solver_advanced(ui, &self.session.case);
        if let Some((field, v)) = amg_pick {
            let r = match v {
                Some(v) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": field, "value": v})),
                None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": field})),
            };
            match r {
                Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                Err(e) => self.error(e),
            }
        }
        if let Some(p) = pressure_pick {
            let r = match p {
                Some(p) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": "linear_solver", "value": p.id()})),
                None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": "linear_solver"})),
            };
            match r {
                Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                Err(e) => self.error(e),
            }
        }
        if let Some(a) = save_fields_pick {
            match self.exec("run.save_fields", serde_json::json!({"every": a.every, "unit": a.unit, "keep": a.keep})) {
                Ok(v) => self.info(format!("saved states: {}", v["in_words"].as_str().unwrap_or(""))),
                Err(e) => self.error(e),
            }
        }
        if let Some(a) = autosave_pick {
            match self.exec("run.autosave", serde_json::json!({"every_minutes": a.every_minutes, "every_steps": a.every_steps, "keep": a.keep})) {
                Ok(v) => self.info(format!("autosave: {}", v["in_words"].as_str().unwrap_or(""))),
                Err(e) => self.error(e),
            }
        }
        if let Some(p) = precision_pick {
            let r = match p {
                Some(p) => self.exec("value.set", serde_json::json!({"node": "solvers/solver", "field": "precision", "value": p.to_string()})),
                None => self.exec("value.reset", serde_json::json!({"node": "solvers/solver", "field": "precision"})),
            };
            match r {
                Ok(v) => self.info(v["explain"].as_str().unwrap_or("").to_string()),
                Err(e) => self.error(e),
            }
        }
        if let Some(m) = set {
            let params = fluidcraft_api::nodeactions::switch_to(&m);
            self.edit_with(Edit::SetSolver { method: m }, params);
        }
        self.apply_rans(None, wall_pick);
        if let (Some(t), Some(name)) = (flow_pick, run_physics(&self.session.case).map(|c| c.name.clone())) {
            self.exec_command("physics.set", serde_json::json!({ "name": name, "turbulence": t.id() }), false);
        }
        if make_auto {
            self.auto_turbulence();
        }
        if let Some(m) = use_mesh {
            self.edit(Edit::UseMesh { mesh: m });
        }
    }

    fn stop_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(i) = self.session.case.stopping.find(name) else {
            return;
        };
        let timing = self.timing();
        let reports: Vec<String> = self.session.case.reports.iter().map(|r| r.name.clone()).collect();
        let whole_force: Vec<String> = self.session.case.reports.iter().filter(|r| r.is_whole_force()).map(|r| r.name.clone()).collect();
        // what the numbers of a criterion on one of them are
        let (all, none) = (crate::watched::Watched::all(&self.session.case), crate::watched::Watched::default());
        let watched = |name: &str| all.iter().find(|w| w.name == name).unwrap_or(&none);
        let run_kind = self.session.case.solver.method.run_kind();
        let steady = run_kind == RunKind::Steady;
        let equations = self.session.case.residual_equations();
        // expression reports with the parameters' values, as the run takes them
        let bound = self.session.case_of_run().reports_with_parameters();
        let status = self.run.as_ref().and_then(|r| {
            let ctx = r.ctx?;
            // a steady run counts iterations
            let (dt, pass) = timing.or(steady.then_some((1.0, f64::INFINITY)))?;
            let last = r.samples.last()?;
            // as the residual plot shows them, which the run's residual limit reads
            let shown = r.residuals.last().map(|x| x.shown(self.session.case.residual_normalisation())).unwrap_or_default();
            let residuals = if steady { &shown[..] } else { &[] };
            let p = Progress {
                step: last.step,
                time: last.time,
                wall: r.started.elapsed().as_secs_f64(),
                dt,
                dt_varies: false,
                pass_time: pass,
                samples: &r.samples,
                reports: &bound,
                ctx,
                residuals,
            };
            let c = self.session.case.stopping.get(i)?;
            // the inner-iteration criteria end time steps, not the run
            (c.kind.applies_to(run_kind) && c.kind.ends_run()).then(|| c.met(&p))
        });
        // its numbers can follow parameters (ƒx)
        let fx = crate::expr_input::Fx::of(&self.session.case, &format!("stopping/{name}"));
        // a residual limit reads the residuals as the case's residual plot shows them
        let reads = match self.session.case.residual_plot() {
            Some(m) => format!("{}, as plot \"{}\" shows them", m.normalisation.label(), m.name),
            None => format!("{} (the case has no residual plot)", Normalisation::Solver.label()),
        };
        let mut asked = vec![];
        // FluidCraft's suggestions (value.list): "Auto" while a setting is one, Reset puts it back
        let suggested = fluidcraft_api::values::stop_rows(&self.session.case, timing.map(|t| t.1), false);
        let node = format!("stopping/{name}");
        let badge = |ui: &mut egui::Ui, field: &str, asked: &mut Vec<Command>| {
            let Some(r) = suggested.iter().find(|r| r["node"] == node.as_str() && r["field"] == field) else { return };
            if let Some(crate::quantity::Typed::Reset) = crate::quantity::source_with(ui, r["auto"] == true, r["explain"].as_str().unwrap_or_default(), false) {
                asked.push(Command::Exec("value.reset".into(), serde_json::json!({"node": node, "field": field})));
            }
        };
        grid(ui, &mut |ui| {
            let c = self.session.case.stopping.get_mut(i).unwrap();
            field(ui, "Enabled");
            ui.checkbox(&mut c.enabled, "");
            ui.end_row();
            if c.kind.ends_run() {
                field(ui, "Logic");
                in_row(ui, |ui| {
                    ui.selectable_value(&mut c.logic, Logic::Or, "Or").on_hover_text("this criterion alone stops the run");
                    ui.selectable_value(&mut c.logic, Logic::And, "And").on_hover_text("the run stops when all 'and' criteria are met together");
                });
                ui.end_row();
            }
            let limit = c.step_limit(timing.map_or(1.0, |t| t.0), timing.map_or(1.0, |t| t.1));
            match &mut c.kind {
                StopKind::PhysicalTime { seconds } => {
                    field(ui, "Physical time");
                    in_row(ui, |ui| {
                        fx.number(ui, "seconds", &mut asked, |ui| {
                            ui.add(egui::DragValue::new(seconds).range(1e-9..=1e9).speed(0.01).custom_formatter(|v, _| fmt_num(v)).suffix(" s"));
                        })
                    });
                    ui.end_row();
                }
                StopKind::FlowThroughs { passes } => {
                    field(ui, "Flow-throughs");
                    in_row(ui, |ui| {
                        fx.number(ui, "passes", &mut asked, |ui| {
                            ui.add(egui::DragValue::new(&mut *passes).range(0.01..=1000.0).speed(0.1));
                        })
                    });
                    ui.end_row();
                    if let Some((_, pass)) = timing {
                        field(ui, "Physical time");
                        ui.label(format!("{:.4} s", *passes * pass));
                        ui.end_row();
                    }
                }
                StopKind::Steps { steps } => {
                    field(ui, "Steps");
                    in_row(ui, |ui| {
                        fx.number(ui, "steps", &mut asked, |ui| {
                            ui.add(egui::DragValue::new(steps).range(1..=usize::MAX / 4).speed(10.0));
                        })
                    });
                    ui.end_row();
                }
                StopKind::WallTime { seconds } => {
                    field(ui, "Run time");
                    in_row(ui, |ui| {
                        fx.number(ui, "seconds", &mut asked, |ui| {
                            let mut min = *seconds / 60.0;
                            if ui.add(egui::DragValue::new(&mut min).range(0.01..=1e6).speed(1.0).suffix(" min")).changed() {
                                *seconds = min * 60.0;
                            }
                        })
                    });
                    ui.end_row();
                }
                StopKind::Residual { equations: watched, below } => {
                    field(ui, "Residuals below").on_hover_text(
                        "The run stops once the residuals of the equations below have dropped under this limit, as the residual plot shows them. \
                         STAR-CCM+: Minimum limit of a residual monitor criterion; Fluent: absolute criteria of the residual monitors",
                    );
                    let speed = below.abs().max(1e-30) * 0.05;
                    in_row(ui, |ui| {
                        ui.add(egui::DragValue::new(below).range(1e-30..=1e3).speed(speed).custom_formatter(|v, _| format!("{v:e}")).custom_parser(|t| t.trim().parse().ok()));
                        badge(ui, "below", &mut asked);
                    });
                    ui.end_row();
                    field(ui, "Normalisation").on_hover_text(
                        "The limit reads the residuals as the case's residual plot shows them (the first one, if there are several), so the \
                         numbers you see are the numbers that stop the run. Change it on that plot. STAR-CCM+: the residual monitor's \
                         Normalization; Fluent: Normalize in Residual Monitors",
                    );
                    ui.label(&reads);
                    ui.end_row();
                    field(ui, "Equations");
                    ui.vertical(|ui| {
                        let mut all = watched.is_empty();
                        if ui.checkbox(&mut all, "all of them").on_hover_text("every residual the solver reports").changed() {
                            *watched = if all { vec![] } else { equations.clone() };
                        }
                        if !all {
                            // the case's equations, and any it does not solve (in red)
                            let mut shown = equations.clone();
                            shown.extend(watched.iter().filter(|w| !equations.contains(w)).cloned());
                            for e in shown {
                                let mut on = watched.contains(&e);
                                let text = if equations.contains(&e) { RichText::new(&e) } else { RichText::new(&e).color(crate::preflight::error_text(ui)) };
                                if ui.checkbox(&mut on, text).changed() {
                                    if on {
                                        watched.push(e.clone());
                                    } else {
                                        watched.retain(|w| *w != e);
                                    }
                                }
                            }
                        }
                    });
                    ui.end_row();
                }
                StopKind::Asymptotic { report, window, tolerance, relative, start, basis } => {
                    field(ui, "Report");
                    egui::ComboBox::from_id_salt("asym_report").selected_text(report.clone()).show_ui(ui, |ui| {
                        for r in &reports {
                            ui.selectable_value(report, r.clone(), r);
                        }
                    });
                    ui.end_row();
                    // a steady run counts iterations; a run in time seconds or time steps
                    if !steady {
                        field(ui, "Window in").on_hover_text("what the window and the start count");
                        let was = *basis;
                        in_row(ui, |ui| {
                            ui.selectable_value(basis, Basis::Time, "Seconds").on_hover_text("simulated time");
                            ui.selectable_value(basis, Basis::Iterations, "Time steps").on_hover_text("one sample per time step");
                        });
                        // the same window in the other unit, through the time step
                        if let (true, Some((dt, _))) = (*basis != was, timing) {
                            let to_steps = |t: f64| (t / dt).round();
                            (*window, *start) = match basis {
                                Basis::Iterations => (to_steps(*window).max(1.0), to_steps(*start)),
                                Basis::Time => (*window * dt, *start * dt),
                            };
                        }
                        ui.end_row();
                    }
                    let unit = if steady { "iterations" } else if *basis == Basis::Iterations { "time steps" } else { "s" };
                    field(ui, "Window").on_hover_text("the report must stay within the variation below over this last stretch of the run");
                    in_row(ui, |ui| {
                        fx.number(ui, "window", &mut asked, |ui| {
                            ui.add(counted(&mut *window, if unit == "s" { 1e-9 } else { 1.0 }, unit));
                        });
                        badge(ui, "window", &mut asked);
                    });
                    ui.end_row();
                    if let (Some((_, pass)), Basis::Time, false) = (timing, *basis, steady) {
                        ui.label("");
                        ui.weak(format!("= {:.2} flow-throughs", *window / pass));
                        ui.end_row();
                    }
                    field(ui, "Check from");
                    in_row(ui, |ui| {
                        fx.number(ui, "start", &mut asked, |ui| {
                            ui.add(counted(&mut *start, 0.0, unit)).on_hover_text("ignore the start-up transient");
                        });
                        badge(ui, "start", &mut asked);
                    });
                    ui.end_row();
                    let row = field(ui, "Max. variation");
                    if steady && *relative && whole_force.contains(report) {
                        row.on_hover_text(format!("the rest of the force on the part must stand still too: within {}, as a share of the whole force. A drag can stand still for a while with the lift on its way", rest_stands(*tolerance)));
                    }
                    in_row(ui, |ui| {
                        // bound, the tolerance is a fraction (0.01 for 1 %)
                        fx.number(ui, "tolerance", &mut asked, |ui| {
                            if *relative {
                                let mut pct = *tolerance * 100.0;
                                if ui.add(egui::DragValue::new(&mut pct).range(0.0..=100.0).speed(0.01).max_decimals(4).suffix(" %")).changed() {
                                    *tolerance = pct / 100.0;
                                }
                            } else {
                                ui.add(egui::DragValue::new(&mut *tolerance).range(0.0..=1e9).speed(1e-4).custom_formatter(|v, _| fmt_num(v)).suffix(watched(report).suffix()));
                            }
                        });
                        watched(report).relative(ui, relative);
                        badge(ui, "tolerance", &mut asked);
                    });
                    ui.end_row();
                }
                StopKind::ReportLimit { report, value, above, start, basis } => {
                    field(ui, "Report");
                    egui::ComboBox::from_id_salt("limit_report").selected_text(report.clone()).show_ui(ui, |ui| {
                        for r in &reports {
                            ui.selectable_value(report, r.clone(), r);
                        }
                    });
                    ui.end_row();
                    field(ui, "Stop when it is");
                    in_row(ui, |ui| {
                        ui.selectable_value(above, false, "Below").on_hover_text("the report has dropped below the value (STAR-CCM+: Minimum)");
                        ui.selectable_value(above, true, "Above").on_hover_text("the report has risen above the value (STAR-CCM+: Maximum)");
                        watched(report).limit(ui, &fx, value, &mut asked);
                    });
                    ui.end_row();
                    let unit = if *basis == Basis::Time { "s" } else if steady { "iterations" } else { "time steps" };
                    field(ui, "Check from");
                    in_row(ui, |ui| {
                        fx.number(ui, "start", &mut asked, |ui| {
                            ui.add(counted(&mut *start, 0.0, unit)).on_hover_text("ignore the start-up transient");
                        })
                    });
                    ui.end_row();
                }
                StopKind::StandardDeviation { report, samples, below, relative, start, basis } => {
                    field(ui, "Report");
                    egui::ComboBox::from_id_salt("sd_report").selected_text(report.clone()).show_ui(ui, |ui| {
                        for r in &reports {
                            ui.selectable_value(report, r.clone(), r);
                        }
                    });
                    ui.end_row();
                    field(ui, "Samples").on_hover_text("the last samples the standard deviation is taken over: one an iteration or time step");
                    ui.add(egui::DragValue::new(samples).range(2..=1_000_000).speed(1.0));
                    ui.end_row();
                    field(ui, "Max. standard deviation");
                    in_row(ui, |ui| {
                        fx.number(ui, "below", &mut asked, |ui| {
                            if *relative {
                                let mut pct = *below * 100.0;
                                if ui.add(egui::DragValue::new(&mut pct).range(0.0..=100.0).speed(0.01).max_decimals(4).suffix(" %")).changed() {
                                    *below = pct / 100.0;
                                }
                            } else {
                                ui.add(egui::DragValue::new(&mut *below).range(0.0..=1e9).speed(1e-4).custom_formatter(|v, _| fmt_num(v)).suffix(watched(report).suffix()));
                            }
                        });
                        watched(report).relative(ui, relative);
                    });
                    ui.end_row();
                    let unit = if *basis == Basis::Time { "s" } else if steady { "iterations" } else { "time steps" };
                    field(ui, "Check from");
                    in_row(ui, |ui| {
                        fx.number(ui, "start", &mut asked, |ui| {
                            ui.add(counted(&mut *start, 0.0, unit)).on_hover_text("ignore the start-up transient");
                        })
                    });
                    ui.end_row();
                }
                StopKind::RelativeChange { report, samples, below, start, basis } => {
                    field(ui, "Report");
                    egui::ComboBox::from_id_salt("rc_report").selected_text(report.clone()).show_ui(ui, |ui| {
                        for r in &reports {
                            ui.selectable_value(report, r.clone(), r);
                        }
                    });
                    ui.end_row();
                    field(ui, "Samples").on_hover_text("every change over this many last samples must stay within the limit: one an iteration or time step");
                    ui.add(egui::DragValue::new(samples).range(1..=1_000_000).speed(1.0));
                    ui.end_row();
                    field(ui, "Max. relative change").on_hover_text("from one sample to the next, as a share of the report's value");
                    in_row(ui, |ui| {
                        fx.number(ui, "below", &mut asked, |ui| {
                            let mut pct = *below * 100.0;
                            if ui.add(egui::DragValue::new(&mut pct).range(0.0..=100.0).speed(1e-4).max_decimals(6).suffix(" %")).changed() {
                                *below = pct / 100.0;
                            }
                        });
                    });
                    ui.end_row();
                    let unit = if *basis == Basis::Time { "s" } else if steady { "iterations" } else { "time steps" };
                    field(ui, "Check from");
                    in_row(ui, |ui| {
                        fx.number(ui, "start", &mut asked, |ui| {
                            ui.add(counted(&mut *start, 0.0, unit)).on_hover_text("ignore the start-up transient");
                        })
                    });
                    ui.end_row();
                }
                StopKind::MaxInnerIterations { iterations } => {
                    field(ui, "Inner iterations").on_hover_text("The most inner iterations a time step takes; after them the run goes on to the next time step, whatever the residuals");
                    in_row(ui, |ui| {
                        fx.number(ui, "iterations", &mut asked, |ui| {
                            ui.add(egui::DragValue::new(iterations).range(1..=1000).speed(0.2));
                        });
                        badge(ui, "iterations", &mut asked);
                    });
                    ui.end_row();
                }
                StopKind::InnerResiduals { below } => {
                    field(ui, "Inner residuals below").on_hover_text(
                        "A time step's inner iterations end once the residuals of its equations (momentum, pressure and the transported variables, \
                         not continuity) are below this, as the solver scales them, whatever the residual plot's normalisation",
                    );
                    in_row(ui, |ui| {
                        fx.number(ui, "below", &mut asked, |ui| {
                            let speed = below.abs().max(1e-30) * 0.05;
                            ui.add(egui::DragValue::new(below).range(1e-30..=1e3).speed(speed).custom_formatter(|v, _| format!("{v:e}")).custom_parser(|t| t.trim().parse().ok()));
                        });
                        badge(ui, "below", &mut asked);
                    });
                    ui.end_row();
                }
            }
            if let (Some(n), Some((dt, _))) = (limit, timing) {
                field(ui, "Equals");
                ui.label(format!("{n} steps, {:.4} s", n as f64 * dt));
                ui.end_row();
            }
            if let Some(why) = c.kind.not_applicable(run_kind) {
                field(ui, "Not used");
                ui.weak(why);
                ui.end_row();
            }
            if let Some(met) = status {
                field(ui, "Now");
                ui.label(if met { "met" } else { "not met yet" });
                ui.end_row();
            }
        });
        self.asked(ui, asked);
    }

    fn report_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(i) = self.session.case.reports.find(name) else {
            return;
        };
        let row = self.report_row(self.session.case.reports.get(i).unwrap());
        let value = row.as_ref().and_then(|x| Some((x.read(x.latest?), x.read(x.mean?))));
        let going = self.running();
        let settles = !self.session.case.reports.get(i).unwrap().of_the_run();
        let stands = row.as_ref().filter(|x| settles && x.step.is_some()).map(|x| fluidcraft_api::report_table::in_words(x, going));
        // added while the run goes: when it gets values
        let pending = row.and_then(|x| x.pending);
        // the reference values the case's coefficients take now (the run's without a part)
        let rctx = self.session.report_context().or_else(|| self.run.as_ref().and_then(|r| r.ctx));
        let areas: Vec<String> = self.session.case.reports.iter().filter(|r| !r.needs_run()).map(|r| r.name.clone()).collect();
        let cur = self.session.case.reports.get(i).unwrap().clone();
        let used = rctx.as_ref().and_then(|c| cur.reference(c));
        // why each reference value is what it is, as value.explain says
        let rows = fluidcraft_api::values::report_rows(&self.session.case, rctx.as_ref(), false);
        let node = format!("reports/{name}");
        let explain = |field: &str| rows.iter().find(|r| r["node"] == node.as_str() && r["field"] == field).and_then(|r| r["explain"].as_str()).unwrap_or_default().to_string();
        // the reference values (and a frontal area's settings) change on a copy, set through
        // the command layer when a field is let go: one undo step per change
        let mut draft = match self.report_draft.0.take() {
            Some(d) if d.name == cur.name && self.report_draft.1 => d,
            _ => cur.clone(),
        };
        let mut state = (false, false);
        let mut to_middle = false;
        // derived point probes a probe report can take its point from
        let points: Vec<(String, [f64; 3])> = self
            .session
            .case
            .derived_parts
            .iter()
            .filter_map(|d| match d.shape {
                fluidcraft_case::scene::PartShape::Point { at } => Some((d.name.clone(), at)),
                _ => None,
            })
            .collect();
        // the named surfaces a force or moment report can be taken on (the parts', or an imported
        // mesh's walls), and every name a typed pattern may match: the same with the lattice
        // solver, which has no loads on the domain's walls, and with the finite-volume solver the
        // domain's walls and an imported mesh's patches too
        let known = if cur.needs_run() { self.session.case.load_surfaces() } else { self.session.case.part_surfaces() };
        let fv = matches!(self.session.case.solver.method, SolverMethod::FvRans { .. });
        let valid = if fv { self.session.case.report_surfaces() } else { known.clone() };
        // what a surface statistic can be taken on, and the fields it can read
        let choices = match &cur.kind {
            ReportKind::Volume { .. } => self.session.case.volume_part_choices(),
            ReportKind::Surface { .. } | ReportKind::PressureDrop { .. } => self.session.case.report_part_choices(),
            _ => vec![],
        };
        let fields: Vec<(String, String)> = if matches!(cur.kind, ReportKind::Surface { .. } | ReportKind::Volume { .. } | ReportKind::Probe { field: Some(_), .. }) {
            fluidcraft_api::scenes::catalog(&self.session.case, self.field_views.fields.as_deref()).into_iter().filter(|i| i.error.is_none()).map(|i| (i.name, i.unit)).collect()
        } else {
            vec![]
        };
        let lattice = matches!(self.session.case.solver.method, SolverMethod::Lbm { .. });
        // whether it is one that this solver does not give
        let not_here = lattice && cur.needs_finite_volume(&self.session.case.carried_on_lattice().at_points());
        // the reports a statistic can be taken of, and where the run is (a window from now on)
        let others: Vec<String> = self.session.case.reports.iter().filter(|r| r.name != cur.name).map(|r| r.name.clone()).collect();
        // what an expression can use
        let (all_reports, values) = match cur.kind {
            ReportKind::Expression { .. } => (self.session.case.reports.clone(), self.session.case.parameter_values()),
            _ => Default::default(),
        };
        // the unit its values are shown in; a temperature has a zero of its own in °C
        let unit = fluidcraft::case::shown_as(&self.session.case.reports, &cur).unit;
        let temperature = fluidcraft::reports::gives_temperatures(&self.session.case.reports.0, &cur);
        let mut asked = vec![];
        let now_at = self.session.run.as_ref().and_then(|r| r.progress(|p| p.samples.last().map(|x| (x.step, x.time))));
        // the surfaces a list has the mouse over, for the 3D views to highlight
        let mut hovered = None;
        grid(ui, &mut |ui| {
            let r = self.session.case.reports.get_mut(i).unwrap();
            field(ui, "Type");
            ui.label(report_kind_label(&r.kind));
            ui.end_row();
            let si_unit = r.unit().into_owned();
            if let ReportKind::Probe { at, quantity, field: fref, at_part, .. } = &mut draft.kind {
                field(ui, "Point").on_hover_text("Where the field is read, in the part's coordinates (STAR-CCM+: point probe). Outside the flow there is no value");
                ui.add_enabled_ui(at_part.is_none(), |ui| {
                    ui.vertical(|ui| {
                        let before = *at;
                        crate::xyz::point(ui, at, 0.01);
                        state.1 |= *at != before;
                    });
                });
                ui.end_row();
                if !points.is_empty() || at_part.is_some() {
                    field(ui, "Follows part").on_hover_text("The probe sits at a point probe part (Derived parts): moving the part moves the probe. None: the point above");
                    egui::ComboBox::from_id_salt("probe part").selected_text(at_part.as_deref().unwrap_or("none")).show_ui(ui, |ui| {
                        if ui.selectable_label(at_part.is_none(), "none").clicked() && at_part.is_some() {
                            *at_part = None;
                            state.1 = true;
                        }
                        for (name, p) in &points {
                            if ui.selectable_label(at_part.as_deref() == Some(name.as_str()), name).clicked() && at_part.as_deref() != Some(name.as_str()) {
                                *at_part = Some(name.clone());
                                *at = *p;
                                if fref.is_none() {
                                    *fref = Some(quantity.as_field());
                                }
                                state.1 = true;
                            }
                        }
                    });
                    ui.end_row();
                }
                if let Some(f) = fref {
                    field(ui, "Field").on_hover_text("The field read at the point, any field a scene can show; a vector's component or magnitude");
                    in_row(ui, |ui| {
                        egui::ComboBox::from_id_salt("probe field").selected_text(f.name.as_str()).show_ui(ui, |ui| {
                            for (n, u) in &fields {
                                let text = if u.is_empty() { n.clone() } else { format!("{n} [{u}]") };
                                if ui.selectable_label(f.name == *n, text).clicked() && f.name != *n {
                                    *f = fluidcraft_case::scene::FieldRef::new(n.clone());
                                    state.1 = true;
                                }
                            }
                        });
                        if f.name == "Velocity" {
                            egui::ComboBox::from_id_salt("probe field component").selected_text(f.component.suffix().unwrap_or("magnitude")).show_ui(ui, |ui| {
                                for c in fluidcraft_case::scene::Component::VECTOR {
                                    state.1 |= ui.selectable_value(&mut f.component, c, c.suffix().unwrap_or("magnitude")).changed();
                                }
                            });
                        }
                    });
                } else {
                    field(ui, "Quantity");
                    egui::ComboBox::from_id_salt("probe quantity").selected_text(quantity.label()).show_ui(ui, |ui| {
                        for q in fluidcraft::case::ProbeQuantity::ALL {
                            state.1 |= ui.selectable_value(quantity, q, q.label()).changed();
                        }
                    });
                    if !lattice {
                        ui.end_row();
                        field(ui, "Any field").on_hover_text("Read any field of the solution instead: turbulent kinetic energy, temperature, a field function. Probes of a field are recorded as columns of their own, so a case can have many");
                        if ui.button("Read a field…").clicked() {
                            *fref = Some(quantity.as_field());
                            state.1 = true;
                        }
                    }
                }
                ui.end_row();
            } else if let ReportKind::FrontalArea { normal } = &mut draft.kind {
                field(ui, "Direction").on_hover_text("The part's shadow on a plane square to this direction: its projected area (STAR-CCM+: frontal area report; Fluent: projected surface areas)");
                let mut pick = None;
                egui::ComboBox::from_id_salt("frontal area direction").selected_text(fluidcraft::reference::direction_name(*normal)).show_ui(ui, |ui| {
                    for (t, d) in [("X", [1.0, 0.0, 0.0]), ("Y", [0.0, 1.0, 0.0]), ("Z", [0.0, 0.0, 1.0])] {
                        if ui.selectable_label(*normal == d, t).clicked() {
                            pick = Some(d);
                        }
                    }
                });
                if let Some(d) = pick.filter(|d| d != normal) {
                    *normal = d;
                    state.1 = true;
                }
                ui.end_row();
                field(ui, "Surfaces").on_hover_text("The named surfaces whose shadow is taken; the whole part when none is ticked. A name with * takes every surface it matches.");
                let before = draft.surfaces.clone();
                hovered = surfaces_picker(ui, &mut draft.surfaces, &known, &known, &r.name).or(hovered.take());
                state.1 |= draft.surfaces != before;
                ui.end_row();
            } else if matches!(r.kind, ReportKind::CourantMax | ReportKind::CourantMean) {
                field(ui, "Reads").on_hover_text("The flow Courant number of every cell at each time step: speed times time step over cell size (STAR-CCM+: Convective Courant Number; Fluent: Courant Number). It needs a run in time of the finite-volume solver");
                ui.label(if matches!(r.kind, ReportKind::CourantMax) { "largest over the cells" } else { "mean over the cells" });
                ui.end_row();
            } else if let ReportKind::Surface { statistic, field: fref, parts, .. } = &mut draft.kind {
                field(ui, "Statistic").on_hover_text("What is computed over the parts' faces: an average weighted by area or by mass flow, the flow through them, the integral, extremes, the spread or the uniformity (STAR-CCM+: surface average, mass flow averaged, mass flow, uniformity; Fluent: surface integrals)");
                egui::ComboBox::from_id_salt("surface statistic").selected_text(statistic.label()).show_ui(ui, |ui| {
                    for s in fluidcraft::reports::SurfaceStat::ALL {
                        state.1 |= ui.selectable_value(statistic, s, s.label()).changed();
                    }
                });
                ui.end_row();
                if statistic.uses_field() {
                    field(ui, "Field").on_hover_text("The field whose statistic is taken, any field a scene can show; a vector's component or magnitude");
                    in_row(ui, |ui| {
                        egui::ComboBox::from_id_salt("surface statistic field").selected_text(fref.name.as_str()).show_ui(ui, |ui| {
                            for (n, u) in &fields {
                                let text = if u.is_empty() { n.clone() } else { format!("{n} [{u}]") };
                                if ui.selectable_label(fref.name == *n, text).clicked() && fref.name != *n {
                                    *fref = fluidcraft_case::scene::FieldRef::new(n.clone());
                                    state.1 = true;
                                }
                            }
                        });
                        if fref.name == "Velocity" {
                            egui::ComboBox::from_id_salt("surface statistic component").selected_text(fref.component.suffix().unwrap_or("magnitude")).show_ui(ui, |ui| {
                                for c in fluidcraft_case::scene::Component::VECTOR {
                                    state.1 |= ui.selectable_value(&mut fref.component, c, c.suffix().unwrap_or("magnitude")).changed();
                                }
                            });
                        }
                    });
                    ui.end_row();
                }
                field(ui, "Boundaries and parts").on_hover_text("The boundaries and derived parts the statistic is taken over, together (STAR-CCM+: the report's parts). Mass flows are positive out of the fluid: an inlet's is negative; through a plane they go along its normal.");
                state.1 |= parts_picker(ui, parts, &choices, None, "surface statistic parts");
                ui.end_row();
            } else if let ReportKind::Volume { statistic, field: fref, parts, .. } = &mut draft.kind {
                field(ui, "Statistic").on_hover_text("What is computed over the cells: averages weighted by volume or by mass, integrals, extremes, or the volume or the mass itself (STAR-CCM+: volume average, volume integral, mass average; Fluent: volume integrals)");
                egui::ComboBox::from_id_salt("volume statistic").selected_text(statistic.label()).show_ui(ui, |ui| {
                    for s in fluidcraft::reports::VolumeStat::ALL {
                        state.1 |= ui.selectable_value(statistic, s, s.label()).changed();
                    }
                });
                ui.end_row();
                if statistic.uses_field() {
                    field(ui, "Field").on_hover_text("The field whose statistic is taken, any field a scene can show; a vector's component or magnitude");
                    in_row(ui, |ui| {
                        egui::ComboBox::from_id_salt("volume field").selected_text(fref.name.as_str()).show_ui(ui, |ui| {
                            for (n, u) in &fields {
                                let text = if u.is_empty() { n.clone() } else { format!("{n} [{u}]") };
                                if ui.selectable_label(fref.name == *n, text).clicked() && fref.name != *n {
                                    *fref = fluidcraft_case::scene::FieldRef::new(n.clone());
                                    state.1 = true;
                                }
                            }
                        });
                        if fref.name == "Velocity" {
                            egui::ComboBox::from_id_salt("volume field component").selected_text(fref.component.suffix().unwrap_or("magnitude")).show_ui(ui, |ui| {
                                for c in fluidcraft_case::scene::Component::VECTOR {
                                    state.1 |= ui.selectable_value(&mut fref.component, c, c.suffix().unwrap_or("magnitude")).changed();
                                }
                            });
                        }
                    });
                    ui.end_row();
                }
                field(ui, "Regions and parts").on_hover_text("The cells the statistic is taken over, together: whole regions, solids that conduct heat, and the cells inside a box, sphere or cylinder or where a threshold holds (derived parts). STAR-CCM+: the report's parts; Fluent: the cell zones");
                state.1 |= parts_picker(ui, parts, &choices, None, "volume parts");
                ui.end_row();
            } else if let ReportKind::System { quantity } = &mut draft.kind {
                field(ui, "Quantity").on_hover_text("What the run reports about itself at every sample");
                egui::ComboBox::from_id_salt("system quantity").selected_text(quantity.label()).show_ui(ui, |ui| {
                    for q in fluidcraft::reports::SystemQuantity::ALL {
                        state.1 |= ui.selectable_value(quantity, q, q.label()).changed();
                    }
                });
                ui.end_row();
            } else if let ReportKind::CentreOfPressure { direction, plane, coordinate } = &mut draft.kind {
                field(ui, "Force direction").on_hover_text("The force whose centre of pressure is found: its part along this direction (STAR-CCM+: centre of pressure report)");
                let before = *direction;
                crate::xyz::direction(ui, direction);
                state.1 |= *direction != before;
                ui.end_row();
                field(ui, "Plane").on_hover_text("The point is found on the plane across this axis at this value, in the part's coordinates");
                in_row(ui, |ui| {
                    egui::ComboBox::from_id_salt("centre of pressure plane").selected_text(format!("across {}", plane.axis.label())).show_ui(ui, |ui| {
                        for a in fluidcraft::reports::CopAxis::ALL {
                            state.1 |= ui.selectable_value(&mut plane.axis, a, format!("across {}", a.label())).changed();
                        }
                    });
                    state.1 |= ui.add(crate::xyz::dragged(&mut plane.value, "m", 0.01)).changed();
                });
                ui.end_row();
                field(ui, "Gives").on_hover_text("The coordinate of the point this report gives");
                let shown = Report::cop_coordinate(*plane, *coordinate);
                egui::ComboBox::from_id_salt("centre of pressure coordinate").selected_text(format!("{} of the point", shown.label())).show_ui(ui, |ui| {
                    for a in fluidcraft::reports::CopAxis::ALL {
                        if ui.selectable_label(shown == a, format!("{} of the point", a.label())).clicked() {
                            *coordinate = Some(a);
                            state.1 = true;
                        }
                    }
                });
                ui.end_row();
                field(ui, "Surfaces").on_hover_text("The named surfaces the force is taken on; the whole part when none is ticked. Named surfaces need a finite-volume run");
                let before = draft.surfaces.clone();
                hovered = surfaces_picker(ui, &mut draft.surfaces, &known, &valid, &r.name).or(hovered.take());
                state.1 |= draft.surfaces != before;
                ui.end_row();
            } else if let ReportKind::PressureDrop { from, to, pressure, weighting } = &mut draft.kind {
                field(ui, "Pressure").on_hover_text("Total pressure (p + ½ ρ |u|²) drops with the losses on the way; static pressure also with the change in speed");
                egui::ComboBox::from_id_salt("pressure drop pressure").selected_text(pressure.label()).show_ui(ui, |ui| {
                    for p in [fluidcraft::reports::PressureKind::Total, fluidcraft::reports::PressureKind::Static] {
                        state.1 |= ui.selectable_value(pressure, p, p.label()).changed();
                    }
                });
                ui.end_row();
                field(ui, "Averaged by").on_hover_text("How the pressure is averaged over each side: by the mass flow through each face, or by its area (STAR-CCM+: mass flow averaged or surface average)");
                egui::ComboBox::from_id_salt("pressure drop weighting").selected_text(weighting.label()).show_ui(ui, |ui| {
                    for w in [fluidcraft::reports::Weighting::MassFlow, fluidcraft::reports::Weighting::Area] {
                        state.1 |= ui.selectable_value(weighting, w, w.label()).changed();
                    }
                });
                ui.end_row();
                field(ui, "From boundaries").on_hover_text("The boundaries the pressure is taken on first (STAR-CCM+: pressure drop report's high-pressure parts); the inlets when none is ticked");
                state.1 |= parts_picker(ui, from, &choices, Some("the inlets"), "pressure drop from");
                ui.end_row();
                field(ui, "To boundaries").on_hover_text("The boundaries the pressure is taken on last; the outlets when none is ticked");
                state.1 |= parts_picker(ui, to, &choices, Some("the outlets"), "pressure drop to");
                ui.end_row();
            } else if let ReportKind::Expression { .. } = &r.kind {
                field(ui, "Expression").on_hover_text("Worked out at every sample from other reports and the parameters: ${Drag force} / ${Lift force}, ${Pressure drop} / (0.5 * rho * U_inf^2). Write a report or a parameter as ${Name} (bare when it is one word), numbers with their units, + − × ÷ ^ and functions; Time and Step are the sample's. Tab completes a name. Its unit comes from what it uses (STAR-CCM+: expression report; Fluent: named expression of report definitions)");
                ui.vertical(|ui| asked = crate::report_expr::expression_box(ui, &all_reports, &values, r, value.map(|v| v.0), &unit));
                ui.end_row();
            } else if let ReportKind::Statistic { of, statistic, window, .. } = &mut draft.kind {
                field(ui, "Of report").on_hover_text("The report whose values the statistic is taken of, sample by sample (STAR-CCM+: the statistics report's monitor)");
                egui::ComboBox::from_id_salt("statistic of").selected_text(of.as_str()).show_ui(ui, |ui| {
                    for n in &others {
                        if ui.selectable_label(of == n, n.as_str()).clicked() && of != n {
                            *of = n.clone();
                            state.1 = true;
                        }
                    }
                });
                ui.end_row();
                field(ui, "Statistic").on_hover_text("What is taken of the values in the window: their mean, minimum, maximum, standard deviation, root mean square (RMS) or sum (STAR-CCM+: statistics report; Fluent: Average Over gives the mean)");
                egui::ComboBox::from_id_salt("statistic kind").selected_text(statistic.label()).show_ui(ui, |ui| {
                    for k in fluidcraft::reports::SampleStat::ALL {
                        state.1 |= ui.selectable_value(statistic, k, k.label()).changed();
                    }
                });
                ui.end_row();
                field(ui, "Window of samples").on_hover_text(WINDOW_HINT);
                let mut w = Some(*window);
                window_row(ui, &mut w, None, now_at, "statistic window", &mut state);
                *window = w.unwrap_or_default();
                ui.end_row();
            } else {
                let (direction, about) = match &mut r.kind {
                    ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } => (direction, None),
                    ReportKind::Moment { axis, about } | ReportKind::MomentCoefficient { axis, about, .. } => (axis, Some(about)),
                    _ => unreachable!("drawn above"),
                };
                if let Some(p) = about {
                    field(ui, "Axis").on_hover_text("The moment is taken about this axis, positive by the right-hand rule (STAR-CCM+: moment report axis)");
                    crate::xyz::direction(ui, direction);
                    ui.end_row();
                    field(ui, "Through point").on_hover_text("The axis passes through this point, in the part's coordinates (STAR-CCM+: moment report origin)");
                    ui.vertical(|ui| {
                        crate::xyz::point(ui, p, 0.01);
                        if ui.small_button("Middle of the part").on_hover_text("the middle of the part's bounding box").clicked() {
                            to_middle = true;
                        }
                    });
                    ui.end_row();
                } else {
                    field(ui, "Direction").on_hover_text("The force is projected on this direction (STAR-CCM+: force report direction)");
                    crate::xyz::direction(ui, direction);
                    ui.end_row();
                }
                reference_rows(ui, &r.name.clone(), &mut draft.kind, (used.as_ref(), rctx.is_some_and(|c| c.section)), &areas, &explain, &mut state);
                field(ui, "Surfaces").on_hover_text("The named surfaces the force or moment is taken on (STAR-CCM+: the report's parts); the whole part when none is ticked: the part's own surfaces, not the tunnel's walls, so the friction on a road that moves with the wind is not in it (type domain/z- to take the floor). A name with * takes every surface it matches: Wing/* is every surface of the part Wing.");
                hovered = surfaces_picker(ui, &mut r.surfaces, &known, &valid, &r.name).or(hovered.take());
                ui.end_row();
            }
            // which part of the force, and a value for each surface
            if matches!(r.kind, ReportKind::Force { .. } | ReportKind::ForceCoefficient { .. } | ReportKind::Moment { .. } | ReportKind::MomentCoefficient { .. } | ReportKind::CentreOfPressure { .. }) {
                field(ui, "Part of the force").on_hover_text("The total force, or only the pressure's share or the wall shear's (STAR-CCM+: force report, pressure and shear; Fluent: pressure, viscous and total force). The lattice Boltzmann solver gives the total only");
                in_row(ui, |ui| {
                    egui::ComboBox::from_id_salt("force part").selected_text(draft.part.label()).show_ui(ui, |ui| {
                        for p in fluidcraft::reports::ForcePart::ALL {
                            if ui.add_enabled(!lattice || p.is_total(), egui::Button::selectable(draft.part == p, p.label())).clicked() {
                                draft.part = p;
                                state.1 = true;
                            }
                        }
                    });
                    if lattice {
                        ui.weak("the lattice gives the total only");
                    }
                });
                ui.end_row();
            }
            if matches!(r.kind, ReportKind::Force { .. } | ReportKind::ForceCoefficient { .. } | ReportKind::Moment { .. } | ReportKind::MomentCoefficient { .. } | ReportKind::CentreOfPressure { .. } | ReportKind::Surface { .. }) {
                field(ui, "Per surface").on_hover_text("One more value for each surface it takes in (\"Drag force: Hull/Deck\"), beside the total: the Report values table lists them under it with each share in %, and its plots can show each surface (finite-volume runs)");
                state.1 |= ui.checkbox(&mut draft.per_surface, "a value for each surface").changed();
                ui.end_row();
            }
            // a running mean of any report that comes from a run (a statistic has its own window)
            if r.needs_run() && !matches!(r.kind, ReportKind::Statistic { .. }) {
                field(ui, "Average over").on_hover_text(format!("Off: each sample's own value. Otherwise the mean of its values over the window that ends at each sample, a running mean, which its plots and stopping criteria take; the Report values table takes its mean, minimum and maximum over the window (Fluent: Average Over; STAR-CCM+: a statistics report). {WINDOW_HINT}"));
                window_row(ui, &mut draft.average_over, Some("Off"), now_at, "average over", &mut state);
                ui.end_row();
            }
            let u = if unit.is_empty() { String::new() } else { format!(" {unit}") };
            let number = fluidcraft_api::report_table::number;
            match value {
                Some((last, _)) if !r.needs_run() => {
                    field(ui, "Value");
                    ui.label(format!("{}{u}", number(last))).on_hover_text(format!("{last}{u}, from the part's geometry: no run needed"));
                    ui.end_row();
                }
                Some((last, mean)) => {
                    field(ui, "Value");
                    ui.label(format!("{}{u}", number(last))).on_hover_text(format!("{last}{u}"));
                    ui.end_row();
                    field(ui, if r.average_over.is_some() { "Mean, over the window" } else { "Mean, last quarter" });
                    ui.label(format!("{}{u}", number(mean))).on_hover_text(format!("{mean}{u}; every report's minimum and maximum too: right-click Reports, then Show values"));
                    ui.end_row();
                    if let Some(words) = &stands {
                        field(ui, "At the end")
                            .on_hover_text("Whether the value has come to rest, over the last fifth of the run (over at least the last 100 iterations of one that was cut short)");
                        ui.add(egui::Label::new(words).wrap());
                        ui.end_row();
                    }
                }
                None if !r.needs_run() => {
                    field(ui, "Value");
                    ui.weak("(no part, or no surface of it matches)");
                    ui.end_row();
                }
                None if not_here => {
                    field(ui, "Value");
                    ui.weak("(needs the finite-volume solver)").on_hover_text("The lattice Boltzmann solver gives no values on boundary faces and derived parts");
                    ui.end_row();
                }
                None if pending.is_some() => {
                    field(ui, "Value");
                    let p = pending.unwrap_or_default();
                    ui.weak(format!("({p})")).on_hover_text(pending_hint(p));
                    ui.end_row();
                }
                None => {
                    field(ui, "Value");
                    ui.weak("(run the case)");
                    ui.end_row();
                }
            }
            // the glossary's Display unit explains it on hover
            field(ui, "Display unit");
            display_unit_row(ui, &r.name, &mut draft.display_unit, (&si_unit, temperature), &mut state);
            ui.end_row();
        });
        self.asked(ui, asked);
        if let Some(h) = hovered {
            self.panel_hover = Some(crate::pick::Highlight::of_surfaces(&h));
        }
        self.report_draft = (None, state.0);
        if state.1 {
            if let Some(now) = self.session.case.reports.get(i).cloned() {
                let mut obj = now.clone();
                obj.kind = with_draft(&now.kind, &draft.kind);
                obj.display_unit = draft.display_unit.clone();
                obj.average_over = draft.average_over;
                obj.part = draft.part;
                obj.per_surface = draft.per_surface;
                if !now.needs_run() || matches!(now.kind, ReportKind::CentreOfPressure { .. }) {
                    obj.surfaces = draft.surfaces.clone();
                }
                if obj != now {
                    self.exec_command("object.set", serde_json::json!({ "kind": Kind::Report, "name": now.name, "object": obj }), false);
                }
            }
        } else {
            self.report_draft.0 = Some(draft);
        }
        if to_middle {
            if let Some((lo, hi)) = self.session.part_box() {
                let mid = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
                if let Some(ReportKind::Moment { about, .. } | ReportKind::MomentCoefficient { about, .. }) = self.session.case.reports.get_mut(i).map(|r| &mut r.kind) {
                    *about = mid;
                }
            }
        }
    }

    fn monitor_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(i) = self.session.case.monitors.find(name) else {
            return;
        };
        if let Some(xy) = self.session.case.monitors.get(i).and_then(|m| m.xy.clone()) {
            self.xy_props(ui, name, &xy);
            return;
        }
        if let Some(h) = self.session.case.monitors.get(i).and_then(|m| m.histogram.clone()) {
            self.histogram_props(ui, name, &h);
            return;
        }
        let reports: Vec<String> = self.session.case.reports.iter().map(|r| r.name.clone()).collect();
        // the equations the run reports, or the ones the case's solver and physics solve
        let equations: Vec<String> = match self.run.as_ref().and_then(|r| r.residuals.last()) {
            Some(r) => r.values.iter().map(|r| r.field.clone()).collect(),
            None => self.session.case.residual_equations(),
        };
        let drawn: Vec<String> = match self.session.case.monitors.get(i).and_then(|m| m.equations.clone()) {
            Some(only) => equations.iter().filter(|e| only.contains(e)).cloned().collect(),
            None => equations.clone(),
        };
        let shows = if drawn.is_empty() { "residuals, log scale".to_string() } else { format!("residuals of {}, log scale", drawn.join(", ")) };
        let steady = self.steady_plots();
        // a steady run's residual limit reads the residuals as the case's residual plot shows them
        let limit_reads = (self.session.case.solver.method.run_kind() == RunKind::Steady).then(|| match self.session.case.residual_plot() {
            Some(m) if m.name == name => "A steady run's Residual limit reads the residuals as this plot shows them.".to_string(),
            Some(m) => format!("A steady run's Residual limit reads them as plot \"{}\" shows them.", m.name),
            None => String::new(),
        });
        let mut open = false;
        let mut normalise = None;
        // file tables a plot can draw: each column against the first
        let tables: Vec<(String, String, Vec<String>)> = self.session.case.tables.iter().filter(|t| t.columns.len() > 1).map(|t| (t.name.clone(), t.columns[0].name.clone(), t.columns.iter().skip(1).map(|c| c.name.clone()).collect())).collect();
        let mut series_asks: Vec<serde_json::Value> = vec![];
        grid(ui, &mut |ui| {
            let m = self.session.case.monitors.get_mut(i).unwrap();
            if m.residuals {
                field(ui, "Shows");
                ui.label(&shows).on_hover_text("One curve per equation the solver solves. STAR-CCM+/Fluent: the Residuals plot");
                ui.end_row();
                field(ui, "Normalisation").on_hover_text("How the plot scales each equation's residual. STAR-CCM+: Normalization of a residual monitor; Fluent: Normalize in Residual Monitors");
                egui::ComboBox::from_id_salt(("normalisation", i)).selected_text(m.normalisation.label()).show_ui(ui, |ui| {
                    for n in Normalisation::ALL {
                        if ui.selectable_label(m.normalisation == n, n.label()).on_hover_text(n.describe()).clicked() && m.normalisation != n {
                            normalise = Some(n);
                        }
                    }
                })
                .response
                .on_hover_text(m.normalisation.describe());
                ui.end_row();
                if let Some(t) = limit_reads.as_ref().filter(|t| !t.is_empty()) {
                    ui.label("");
                    ui.weak(t);
                    ui.end_row();
                }
            } else {
                field(ui, "Reports");
                ui.vertical(|ui| {
                    for r in &reports {
                        let mut on = m.reports.contains(r);
                        if ui.checkbox(&mut on, r).changed() {
                            if on {
                                m.reports.push(r.clone());
                            } else {
                                m.reports.retain(|x| x != r);
                            }
                        }
                    }
                });
                ui.end_row();
                if !tables.is_empty() {
                    field(ui, "Measurements").on_hover_text("Columns of file tables (Tools > Tables) drawn beside the reports. STAR-CCM+: a table on a plot; Fluent: File Data");
                    ui.vertical(|ui| {
                        for (t, x, ys) in &tables {
                            for y in ys {
                                let drawn = m.tables.iter().any(|s| s.table == *t && s.y == *y);
                                let mut on = drawn;
                                if ui.checkbox(&mut on, format!("{t}: {y} against {x}")).changed() {
                                    series_asks.push(serde_json::json!({"name": name, "table": t, "y": y, "remove": drawn}));
                                }
                            }
                        }
                    });
                    ui.end_row();
                }
            }
            field(ui, "Horizontal axis");
            if steady {
                // a steady run has no time: its plots count iterations whatever the axis says
                field(ui, "Iteration");
            } else {
                in_row(ui, |ui| {
                    ui.selectable_value(&mut m.x_axis, XAxis::Time, "Physical time");
                    ui.selectable_value(&mut m.x_axis, XAxis::Step, "Step");
                });
            }
            ui.end_row();
            ui.label("");
            open = ui.button("Open").clicked();
            ui.end_row();
        });
        // through the command layer: undo, the journal, and the running case reads them so
        if let Some(n) = normalise {
            self.edit(Edit::SetMonitorNormalisation { name: name.to_string(), normalisation: n });
        }
        for p in series_asks {
            self.exec_command("monitor.table_series", p, false);
        }
        if open {
            self.open_tab(NodeId::obj(Kind::Monitor, name));
        }
        self.monitor_options(ui, name, &equations);
        self.plot_style_sections(ui, name);
    }

    /// The options of a plot of reports (every n-th sample, from where, a running mean, a line
    /// for each surface) or of the residual plot (which equations), on a copy that is set with
    /// object.set (one undo step) once the user lets go of the field.
    fn monitor_options(&mut self, ui: &mut egui::Ui, name: &str, equations: &[String]) {
        use fluidcraft::reports::{SampleEvery, SampleStart};
        let Some(orig) = self.session.case.monitors.by_name(name).cloned() else { return };
        let id = egui::Id::unique(("monitor draft", name.to_string()));
        let (kept, editing): (fluidcraft::case::Monitor, bool) = ui.data(|d| d.get_temp(id)).unwrap_or((orig.clone(), false));
        let mut draft = if editing { kept } else { orig.clone() };
        let mut state = (false, false);
        let breakdown = self.session.case.reports.iter().any(|r| r.per_surface);
        // an id of its own: the grid above, in the same panel, has the other one
        ui.push_id("monitor options", |ui| {
            grid(ui, &mut |ui| {
                if draft.residuals {
                    field(ui, "Equations").on_hover_text("The equations whose residuals the plot draws. Untick one to leave its curve out; the run keeps all of them");
                    ui.vertical(|ui| {
                        for e in equations {
                            let mut on = draft.equations.as_ref().is_none_or(|only| only.contains(e));
                            if ui.checkbox(&mut on, e).changed() {
                                let mut now: Vec<String> = draft.equations.clone().unwrap_or_else(|| equations.to_vec());
                                if on {
                                    now.push(e.clone());
                                    now.sort_by_key(|x| equations.iter().position(|q| q == x));
                                } else if now.len() > 1 {
                                    now.retain(|x| x != e);
                                }
                                draft.equations = if now.len() >= equations.len() { None } else { Some(now) };
                                state.1 = true;
                            }
                        }
                    });
                    ui.end_row();
                    return;
                }
                field(ui, "Sample every").on_hover_text("The plot draws every Nth sample, or the first sample after each interval of simulated time, so a long run stays readable. The run keeps every sample");
                in_row(ui, |ui| {
                    let steps = matches!(draft.sampling.every, SampleEvery::Steps(_));
                    let mut by_steps = steps;
                    ui.selectable_value(&mut by_steps, true, "Samples");
                    ui.selectable_value(&mut by_steps, false, "Seconds");
                    if by_steps != steps {
                        draft.sampling.every = if by_steps { SampleEvery::Steps(1) } else { SampleEvery::Time(1.0) };
                        state.1 = true;
                    }
                    let r = match &mut draft.sampling.every {
                        SampleEvery::Steps(n) => ui.add(egui::DragValue::new(n).range(1..=1_000_000)),
                        SampleEvery::Time(t) => {
                            let speed = (t.abs() * 0.005).max(1e-6);
                            ui.add(egui::DragValue::new(t).range(0.0..=1e12).speed(speed).custom_formatter(|v, _| fmt_num(v)).suffix(" s"))
                        }
                    };
                    state.0 |= r.dragged() || r.has_focus();
                    state.1 |= r.drag_stopped() || r.lost_focus();
                });
                ui.end_row();
                field(ui, "Start at").on_hover_text("The plot draws the samples from this step (a steady run's iteration) or time on");
                in_row(ui, |ui| {
                    let label = |s: &Option<SampleStart>| match s {
                        None => "The first sample",
                        Some(SampleStart::Step(_)) => "Step",
                        Some(SampleStart::Time(_)) => "Time",
                    };
                    let mut pick = None;
                    egui::ComboBox::from_id_salt("sampling start").selected_text(label(&draft.sampling.start)).show_ui(ui, |ui| {
                        for c in [None, Some(SampleStart::Step(0)), Some(SampleStart::Time(0.0))] {
                            if ui.selectable_label(label(&c) == label(&draft.sampling.start), label(&c)).clicked() && label(&c) != label(&draft.sampling.start) {
                                pick = Some(c);
                            }
                        }
                    });
                    if let Some(p) = pick {
                        draft.sampling.start = p;
                        state.1 = true;
                    }
                    let r = match &mut draft.sampling.start {
                        Some(SampleStart::Step(n)) => Some(ui.add(egui::DragValue::new(n).range(0..=1_000_000_000))),
                        Some(SampleStart::Time(t)) => {
                            let speed = (t.abs() * 0.005).max(1e-6);
                            Some(ui.add(egui::DragValue::new(t).range(0.0..=1e12).speed(speed).custom_formatter(|v, _| fmt_num(v)).suffix(" s")))
                        }
                        None => None,
                    };
                    if let Some(r) = r {
                        state.0 |= r.dragged() || r.has_focus();
                        state.1 |= r.drag_stopped() || r.lost_focus();
                    }
                });
                ui.end_row();
                field(ui, "Show running mean").on_hover_text(format!("Each report also draws its mean over the window that ends at each sample, as a dashed line in its colour. {WINDOW_HINT}"));
                window_row(ui, &mut draft.show_mean, Some("Off"), None, "plot mean", &mut state);
                ui.end_row();
                if breakdown {
                    field(ui, "Show each surface").on_hover_text("A line for each surface of a report with a value for each surface (Per surface in its panel), beside its total");
                    state.1 |= ui.checkbox(&mut draft.show_each_surface, "a line for each surface").changed();
                    ui.end_row();
                }
            });
        });
        ui.data_mut(|d| d.insert_temp(id, (draft.clone(), state.0)));
        if state.1 && draft != orig {
            self.exec_command("object.set", serde_json::json!({ "kind": Kind::Monitor, "name": name, "object": draft }), false);
        }
    }

    /// A histogram plot's panel: the field, what it is taken on, bins, range, weighting and
    /// cumulative, on a copy that is set with object.set (one undo step) once the user lets go of
    /// the field; Open; and its axes.
    fn histogram_props(&mut self, ui: &mut egui::Ui, name: &str, orig: &fluidcraft::reports::Histogram) {
        use fluidcraft::reports::{HistogramRange, HistogramWeighting};
        let catalog = fluidcraft_api::scenes::catalog(&self.session.case, self.field_views.fields.as_deref());
        let choices = fluidcraft_api::histogram::part_choices(&self.session.case);
        let id = egui::Id::unique(("histogram draft", name.to_string()));
        let (kept, editing): (fluidcraft::reports::Histogram, bool) = ui.data(|d| d.get_temp(id)).unwrap_or((orig.clone(), false));
        let mut h = if editing { kept } else { orig.clone() };
        let mut state = (false, false);
        let mut open = false;
        grid(ui, &mut |ui| {
            field(ui, "Field").on_hover_text("The field whose values are sorted into bins: any field of the solution, a derived field or a field function (STAR-CCM+: histogram plot, the scalar)");
            let before = h.field.clone();
            let cx = crate::scene_editor::Context {
                catalog: &catalog,
                surfaces: &[],
                parts: &[],
                centre: [0.0; 3],
                size: 1.0,
                speed: 1.0,
                domain: None,
                reports: &[],
                ranges: &[],
                symmetry: &[],
                inlets_inside: None,
            };
            crate::scene_editor::field_picker(ui, "histogram field", &mut h.field, &cx, false, true);
            state.1 |= h.field != before;
            ui.end_row();
            field(ui, "Parts").on_hover_text("What the values are taken on: regions and box, sphere, cylinder or threshold derived parts sort their cells; boundaries and derived surfaces sort their faces. None ticked: the cells of every region");
            ui.vertical(|ui| {
                for (n, what) in &choices {
                    let mut on = h.parts.contains(n);
                    if ui.checkbox(&mut on, n.as_str()).on_hover_text(*what).changed() {
                        h.parts.retain(|p| p != n);
                        if on {
                            h.parts.push(n.clone());
                        }
                        state.1 = true;
                    }
                }
                for n in orig.parts.iter().filter(|p| !choices.iter().any(|c| &c.0 == *p)) {
                    let mut on = true;
                    if ui.checkbox(&mut on, format!("{n} (not in the case)")).on_hover_text("No region, derived part or boundary has this name: untick it").changed() {
                        h.parts.retain(|p| p != n);
                        state.1 = true;
                    }
                }
            });
            ui.end_row();
            field(ui, "Bins").on_hover_text("How many equal-width bins the values are sorted into");
            let r = ui.add(egui::DragValue::new(&mut h.bins).range(1..=10_000));
            state.0 |= r.dragged() || r.has_focus();
            state.1 |= r.drag_stopped() || r.lost_focus();
            ui.end_row();
            field(ui, "Range").on_hover_text("From the lowest to the highest value, or a range you set: values beyond it are left out and their weight is said under the plot");
            in_row(ui, |ui| {
                let auto = matches!(h.range, HistogramRange::Auto);
                let mut is_auto = auto;
                ui.selectable_value(&mut is_auto, true, "Automatic");
                ui.selectable_value(&mut is_auto, false, "Set");
                if is_auto != auto {
                    h.range = if is_auto { HistogramRange::Auto } else { HistogramRange::Fixed { min: 0.0, max: 1.0 } };
                    state.1 = true;
                }
                if let HistogramRange::Fixed { min, max } = &mut h.range {
                    for (label, v) in [("from", min), ("to", max)] {
                        ui.label(label);
                        let speed = (v.abs() * 0.005).max(1e-6);
                        let r = ui.add(egui::DragValue::new(v).speed(speed).custom_formatter(|v, _| fmt_num(v)));
                        state.0 |= r.dragged() || r.has_focus();
                        state.1 |= r.drag_stopped() || r.lost_focus();
                    }
                }
            });
            ui.end_row();
            field(ui, "Weighting").on_hover_text("What each value counts for: one, the cell's volume, the face's area, or the mass flow through the face (STAR-CCM+: Weighted By)");
            in_row(ui, |ui| {
                for w in HistogramWeighting::ALL {
                    state.1 |= ui.selectable_value(&mut h.weighting, w, w.label()).changed();
                }
            });
            ui.end_row();
            field(ui, "Cumulative").on_hover_text("Each bin holds its own weight and that of the bins before it");
            state.1 |= ui.checkbox(&mut h.cumulative, "add up the bins").changed();
            ui.end_row();
            ui.label("");
            open = ui.button("Open").clicked();
            ui.end_row();
        });
        ui.data_mut(|d| d.insert_temp(id, (h.clone(), state.0)));
        if open {
            self.open_tab(NodeId::obj(Kind::Monitor, name));
        }
        if state.1 && h != *orig {
            if let Some(mut m) = self.session.case.monitors.by_name(name).cloned() {
                m.histogram = Some(h);
                self.exec_command("object.set", serde_json::json!({ "kind": Kind::Monitor, "name": name, "object": m }), false);
            }
        }
        self.plot_style_sections(ui, name);
    }

    /// An XY plot's panel: what it is taken on and what it draws, each change one undo step
    /// (object.set); Open; and its axes and series.
    fn xy_props(&mut self, ui: &mut egui::Ui, name: &str, xy: &fluidcraft::case::XyPlot) {
        let catalog = fluidcraft_api::scenes::catalog(&self.session.case, self.field_views.fields.as_deref());
        if let Some(x) = self.xy_plots.panel(ui, &self.session, &catalog, xy) {
            if let Some(mut m) = self.session.case.monitors.by_name(name).cloned() {
                m.xy = Some(x);
                self.exec_command("object.set", serde_json::json!({ "kind": Kind::Monitor, "name": name, "object": m }), false);
            }
        }
        if ui.button("Open").clicked() {
            self.open_tab(NodeId::obj(Kind::Monitor, name));
        }
        self.plot_style_sections(ui, name);
    }

    /// The Axes and Series sections of a plot's panel (PLOT-03), on a copy of its style that is
    /// set with object.set (one undo step) once the user lets go of the field.
    fn plot_style_sections(&mut self, ui: &mut egui::Ui, name: &str) {
        use fluidcraft_case::plotstyle::Axis;
        use fluidcraft_report::plot::{axis_label, ranges};
        let Some(m) = self.session.case.monitors.by_name(name).cloned() else { return };
        let (plot, _) = self.studio_plot(&m);
        let mut draft = match self.style_draft.take() {
            Some((n, d)) if n == m.name => d,
            _ => m.style.clone(),
        };
        // the automatic titles and the ranges in view, as the copy has it
        let mut bare = fluidcraft_report::model::Plot { style: draft.clone(), ..plot.clone() };
        let rg = ranges(&bare);
        bare.style.x.label.clear();
        bare.style.y.label.clear();
        if let Some(a) = bare.style.y2.as_mut() {
            a.label.clear();
        }
        let auto = |axis: Option<Axis>| {
            let l = axis_label(&bare, axis);
            if l.is_empty() {
                "automatic".to_string()
            } else {
                l
            }
        };
        let (auto_x, auto_1, auto_2) = (auto(None), auto(Some(Axis::First)), auto(Some(Axis::Second)));
        ui.add_space(6.0);
        egui::CollapsingHeader::new("Axes").id_salt("plot axes").show(ui, |ui| {
            in_row(ui, |ui| {
                ui.label("Plot title");
                ui.add(egui::TextEdit::singleline(&mut draft.title).hint_text(&m.name).desired_width(170.0)).on_hover_text("Empty: the plot's name");
            });
            ui.separator();
            ui.strong("Horizontal axis");
            let unit = if m.xy.is_some() {
                "m"
            } else if m.histogram.is_some() {
                ""
            } else if m.x_axis == XAxis::Step {
                "steps"
            } else {
                "s"
            };
            crate::plotview::axis_rows(ui, "x", &mut draft.x, &auto_x, rg.x, Some(unit));
            ui.separator();
            ui.strong("First axis");
            crate::plotview::axis_rows(ui, "y", &mut draft.y, &auto_1, rg.first.unwrap_or((0.0, 1.0)), None);
            ui.separator();
            ui.strong("Second axis").on_hover_text("For series in another unit than the first series: it appears when a series is on it");
            let mut y2 = draft.second();
            crate::plotview::axis_rows(ui, "y2", &mut y2, &auto_2, rg.second.unwrap_or((0.0, 1.0)), None);
            draft.y2 = (!y2.is_default()).then_some(y2);
        });
        if !plot.series.is_empty() {
            egui::CollapsingHeader::new("Series").id_salt("plot series").show(ui, |ui| crate::plotview::series_rows(ui, &plot, &mut draft, ui.visuals().dark_mode));
        }
        if draft != m.style {
            if crate::plotview::editing(ui.ctx()) {
                self.style_draft = Some((m.name.clone(), draft));
            } else {
                self.set_plot_style(&m.name, draft);
            }
        }
    }

    fn scene_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(i) = self.session.case.scenes.find(name) else {
            return;
        };
        if matches!(self.session.case.scenes.get(i).unwrap().kind, SceneKind::Field(_)) {
            self.field_scene_props(ui, i, name);
            return;
        }
        let meshes: Vec<String> = self.session.case.meshes.iter().map(|m| m.name.clone()).collect();
        let steady = self.session.case.solver.method.run_kind() == RunKind::Steady;
        let mut open = false;
        grid(ui, &mut |ui| {
            let s = self.session.case.scenes.get_mut(i).unwrap();
            field(ui, "Shows");
            match &mut s.kind {
                SceneKind::Geometry => ui.label("the part in its tunnel"),
                SceneKind::VelocityHorizontal => ui.label("velocity magnitude on a plane across Z"),
                SceneKind::VelocityVertical => ui.label("velocity magnitude on a plane across Y"),
                SceneKind::Mesh { mesh, .. } => {
                    egui::ComboBox::from_id_salt("scene_mesh")
                        .selected_text(mesh.clone())
                        .show_ui(ui, |ui| {
                            for m in &meshes {
                                ui.selectable_value(mesh, m.clone(), m);
                            }
                        })
                        .response
                }
                SceneKind::Field(_) => ui.label("displayers"),
            };
            ui.end_row();
            if matches!(s.kind, SceneKind::VelocityHorizontal | SceneKind::VelocityVertical) {
                use fluidcraft::case::UpdateUnit;
                let u = &mut s.update;
                ui.label("Update").on_hover_text(
                    "How often the picture is redrawn while the case runs (STAR-CCM+: update trigger; Fluent: animation frequency). \
                     Each redraw reads only this plane back from the GPU, so even every step stays cheap.",
                );
                in_row(ui, |ui| {
                    ui.label("every");
                    let speed = if u.unit == UpdateUnit::Steps { 1.0 } else { 0.1 };
                    let min = if u.unit == UpdateUnit::Steps { 1.0 } else { 0.0 };
                    ui.add(egui::DragValue::new(&mut u.every).speed(speed).range(min..=f64::MAX));
                    ui.selectable_value(&mut u.unit, UpdateUnit::Steps, steps_word(steady));
                    // a steady run has no time to simulate; a case that counts it all the same shows it
                    if !steady || u.unit == UpdateUnit::SimSeconds {
                        ui.selectable_value(&mut u.unit, UpdateUnit::SimSeconds, "s simulated").on_hover_text("seconds of physical time in the simulation");
                    }
                    ui.selectable_value(&mut u.unit, UpdateUnit::WallSeconds, "s real time").on_hover_text("seconds on the clock");
                    if u.unit == UpdateUnit::Steps {
                        u.every = u.every.round().max(1.0);
                    }
                });
                ui.end_row();
            }
            ui.label("");
            open = ui.button("Open").clicked();
            ui.end_row();
        });
        if matches!(self.session.case.scenes.get(i).unwrap().kind, SceneKind::VelocityHorizontal | SceneKind::VelocityVertical) {
            ui.add_space(6.0);
            ui.weak(
                "This quick scene cuts the middle of the domain, or the middle of the parts where that passes beside them. While a lattice case runs it shows a flat live picture.",
            );
            let r = ui.button("Make it an editable 3D scene").on_hover_text(
                "Turn it into a field scene: set where the plane lies in X, Y and Z, add more planes and displayers, colour by any field, turn it in 3D and store the camera",
            );
            if r.clicked() {
                self.velocity_plane_to_field_scene(i);
                self.open_tab(NodeId::obj(Kind::Scene, name));
            }
        }
        let info = match &self.session.case.scenes.get(i).unwrap().kind {
            SceneKind::Mesh { .. } => self.mesh_scenes.get(name).map(|m| m.describe()).unwrap_or_default(),
            _ => vec![],
        };
        if !info.is_empty() {
            ui.separator();
            // long values (patch lists, overset facts) wrap inside the side panel
            for (k, v) in info {
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new(k).weak());
                    ui.label(v);
                });
            }
        }
        if open {
            self.open_tab(NodeId::obj(Kind::Scene, name));
        }
    }

    /// The box round the parts, m.
    fn part_metres(&self) -> Option<fluidcraft_api::mesh::PartBox> {
        let scale = self.session.case.tunnel.scale;
        self.part_box.map(|(lo, hi)| (lo.map(|v| v * scale), hi.map(|v| v * scale)))
    }

    /// Make velocity-plane scene `i` a field scene with the same plane (through the middle of the
    /// part before there is a solution), which can then be edited.
    fn velocity_plane_to_field_scene(&mut self, i: usize) {
        let kind = self.session.case.scenes.get(i).unwrap().kind.clone();
        let inside = self.session.case.fluid_inside();
        let f = match self.field_views.fields.as_ref().and_then(|set| fluidcraft_api::scenes::velocity_plane(&kind, set, inside, self.part_metres())) {
            Some(f) => f,
            None => {
                use fluidcraft_case::scene::{ColorBy, ColorScaleSpec, Displayer, FieldRef, FieldScene, RangeSpec, Shape, View};
                let c = self.scene_context().centre;
                let (normal, view, label) = if kind == SceneKind::VelocityVertical { ([0.0, 1.0, 0.0], View::Right, "Plane across Y") } else { ([0.0, 0.0, 1.0], View::Top, "Plane across Z") };
                let part = fluidcraft_api::scenes::grey_part(inside);
                let color = ColorBy::Field { field: FieldRef::new("Velocity"), scale: ColorScaleSpec { range: RangeSpec::Visible, ..ColorScaleSpec::default() } };
                FieldScene { displayers: vec![part, Displayer::new(label, Shape::Section { origin: c, normal }, color)], view, outline: true, axes: true, ..Default::default() }
            }
        };
        self.session.case.scenes.get_mut(i).unwrap().kind = SceneKind::Field(f);
    }

    /// What field scenes are placed and coloured by: every field there is (or will be, before a
    /// run), the boundary names, the middle and size of the part, and the inlet speed.
    fn scene_context(&mut self) -> SceneContext {
        let case = &self.session.case;
        let set = self.field_views.fields.clone();
        let catalog = fluidcraft_api::scenes::catalog(case, set.as_deref());
        let surfaces = set.as_deref().map(|s| fluidcraft_api::scenes::surface_names(s, &self.field_views.part_geometry(case))).unwrap_or_default();
        let (centre, size) = match self.part_metres() {
            Some((lo, hi)) => ([0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a])), [0, 1, 2].map(|a| hi[a] - lo[a]).into_iter().fold(0.0, f64::max)),
            None => ([0.0; 3], 1.0),
        };
        let parts = case.derived_parts.iter().map(|p| (p.name.clone(), p.shape.label(), p.shape.is_surface())).collect();
        let domain = set.as_deref().and_then(|s| s.bounds());
        let reports = case.reports.iter().map(|r| (r.name.clone(), fluidcraft::case::shown_as(&case.reports, r).unit)).collect();
        let symmetry = fluidcraft_api::scenes::symmetry_sides(case);
        let inlets_inside = fluidcraft_api::scenes::inlets_inside(case);
        SceneContext { catalog, surfaces, parts, centre, size, speed: case.tunnel.speed, domain, ranges: vec![], reports, symmetry, inlets_inside }
    }

    /// A derived part placed around the part ("Derived parts > New"); a surface from a file
    /// asks for the file first.
    fn new_derived_part(&mut self, k: crate::derived_parts::NewPart) {
        let c = self.scene_context();
        let mut shape = k.shape(&c.editor());
        if let fluidcraft_case::scene::PartShape::Stl { path, .. } = &mut shape {
            match rfd::FileDialog::new().add_filter("STL", &["stl", "STL"]).pick_file() {
                Some(p) => *path = p,
                None => return,
            }
        }
        let name = match &shape {
            fluidcraft_case::scene::PartShape::Stl { path, .. } => path.file_stem().map_or_else(|| "Surface".to_string(), |s| s.to_string_lossy().into_owned()),
            s => s.label().to_string(),
        };
        let name = self.session.case.derived_parts.unique_name(&name);
        self.edit(Edit::AddDerivedPart { part: fluidcraft_case::scene::DerivedPart::new(name, shape) });
    }

    /// A new field scene that shows derived part `name`, opened: its menu's Show in scene > New
    /// scene.
    fn show_part_in_scene(&mut self, name: &str) {
        match fluidcraft_api::scenes::scene_showing(&self.session.case, &[format!("derived_parts/{name}")]) {
            Ok(scene) => self.show_in_scene("scene.add", serde_json::json!({ "scene": scene })),
            Err(e) => self.error(e),
        }
    }

    /// Show in scene: run `id` (`scene.add` of a new scene, or `scene.add_displayer`) through the
    /// command layer, then open the scene with its new displayer, the last, chosen in its editor.
    fn show_in_scene(&mut self, id: &str, params: serde_json::Value) {
        let scene = params["scene"].as_str().or_else(|| params["scene"]["name"].as_str()).unwrap_or_default().to_string();
        match crate::nodeactions::to_command(id, &params) {
            Command::Edit(e) => self.edit(e),
            Command::Exec(id, p) => self.exec_command(&id, p, true),
            _ => {}
        }
        if let Some(SceneKind::Field(f)) = self.session.case.scenes.by_name(&scene).map(|s| &s.kind) {
            self.scene_editor.choose(&scene, f.displayers.len().saturating_sub(1));
            self.open_tab(NodeId::obj(Kind::Scene, &scene));
        }
    }

    /// A derived part's properties: its shape, the scenes that use it, values on it.
    fn derived_part_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(i) = self.session.case.derived_parts.find(name) else { return };
        let c = self.scene_context();
        let cx = c.editor();
        let set = self.field_views.fields.clone();
        let case = self.session.case.clone();
        let mut part = case.derived_parts.get(i).unwrap().clone();
        let asked = crate::derived_parts::props(ui, &mut part, &case, &cx, set.as_ref(), &mut self.part_panel);
        if Some(&part) != case.derived_parts.get(i) {
            *self.session.case.derived_parts.get_mut(i).unwrap() = part;
        }
        match asked {
            crate::derived_parts::Asked::Open(s) => self.open_tab(NodeId::obj(Kind::Scene, &s)),
            crate::derived_parts::Asked::NewScene => self.show_part_in_scene(name),
            crate::derived_parts::Asked::Commands(c) => self.asked(ui, c),
            crate::derived_parts::Asked::Nothing => {}
        }
    }

    /// Read table `name`'s rows again (`table.extract`, every row) for its tab.
    fn extract_table(&mut self, name: &str) {
        let Some(t) = self.session.case.tables.by_name(name).cloned() else { return };
        let r = self.exec("table.extract", serde_json::json!({ "name": name, "max_rows": 0 }));
        self.tables.set(&t, r);
    }

    /// Write table `name` to a CSV file the user picks (`table.export`); with `every_step`, a
    /// numbered file per saved step of its run beside it.
    fn export_table(&mut self, name: &str, every_step: bool) {
        let file = format!("{name}.csv");
        let Some(p) = rfd::FileDialog::new().add_filter("CSV", &["csv"]).set_file_name(&file).save_file() else { return };
        match self.exec("table.export", serde_json::json!({ "name": name, "path": p, "every_step": every_step })) {
            Ok(r) => match r["wrote"].as_array() {
                Some(files) => self.info(format!("\"{name}\": wrote {} files, one per saved step, beside {}", files.len(), p.display())),
                None => self.info(format!("\"{name}\": wrote {} rows to {}", r["row_count"], p.display())),
            },
            Err(e) => self.error(format!("export table \"{name}\": {e}")),
        }
    }

    /// A table's tab: its rows, read when it opens and whenever its settings change.
    fn table_view(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(t) = self.session.case.tables.by_name(name).cloned() else { return };
        if self.tables.stale(&t) {
            self.extract_table(name);
        }
        match self.tables.ui(ui, &t) {
            Some(crate::tables::Asked::Extract) => self.extract_table(name),
            Some(crate::tables::Asked::Reload) => self.exec_command("table.reload", serde_json::json!({ "name": name }), false),
            Some(crate::tables::Asked::Export) => self.export_table(name, false),
            Some(crate::tables::Asked::ExportEveryStep) => self.export_table(name, true),
            Some(crate::tables::Asked::Info(m)) => self.info(m),
            None => {}
        }
    }

    /// A table's settings; each change is set through `object.set` (one undo step). A file
    /// table's panel is [`crate::tableprops`]: its source, columns and units, and plots.
    fn table_props(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(t) = self.session.case.tables.by_name(name).cloned() else { return };
        if t.extract.is_none() {
            if ui.button("Open the table").on_hover_text("All its rows, with Copy and Export CSV…").clicked() {
                self.open_tab(NodeId::obj(Kind::Table, name));
            }
            let asked = crate::tableprops::show(ui, &self.session.case, name);
            self.asked(ui, asked);
            return;
        }
        let c = self.scene_context();
        let cx = c.editor();
        let mut boundaries: Vec<String> = vec![];
        for b in self.session.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()) {
            if !boundaries.contains(&b.name) {
                boundaries.push(b.name.clone());
            }
        }
        let runs = self.tables.runs(&self.session).to_vec();
        if ui.button("Open the table").on_hover_text("Its rows, with Copy and Export CSV…").clicked() {
            self.open_tab(NodeId::obj(Kind::Table, name));
        }
        if let Some(changed) = crate::tables::props(ui, &t, &cx, &boundaries, &runs) {
            self.exec_command("object.set", serde_json::json!({ "kind": Kind::Table, "name": name, "object": changed }), false);
        }
    }

    /// A field scene from a starting point ("New scene > Field scene"), opened right away.
    fn new_field_scene(&mut self, starter: crate::scene_editor::Starter) {
        let c = self.scene_context();
        let f = crate::scene_editor::new_scene(&c.editor(), starter);
        self.edit(Edit::AddScene { scene: fluidcraft::case::Scene::new(starter.scene_name(), SceneKind::Field(f)) });
    }

    /// A field scene's editor: its displayers and every field the solution has to colour them by.
    fn field_scene_props(&mut self, ui: &mut egui::Ui, i: usize, name: &str) {
        let mut c = self.scene_context();
        c.ranges = self.field_views.ranges(name);
        // a scene draws the physics zones by their names too
        c.parts.extend(fluidcraft_api::scenes::zone_parts(&self.session.case).into_iter().map(|z| (z.name, crate::scene_editor::ZONE, true)));
        let cx = c.editor();
        let open = ui.button("Open the scene").clicked();
        self.scene_pictures(ui, i, name);
        if let SceneKind::Field(f) = &mut self.session.case.scenes.get_mut(i).unwrap().kind {
            self.scene_editor.ui(ui, name, f, &cx, self.field_views.current_view(name));
        }
        if open {
            self.open_tab(NodeId::obj(Kind::Scene, name));
        }
    }

    /// A field scene's Save a picture every, set through `object.set` (also while the case runs).
    fn scene_pictures(&mut self, ui: &mut egui::Ui, i: usize, name: &str) {
        let Some(mut sc) = self.session.case.scenes.get(i).cloned() else { return };
        let steady = self.session.case.solver.method.run_kind() == RunKind::Steady;
        let SceneKind::Field(f) = &mut sc.kind else { return };
        if let Some(h) = crate::pictures::ui(ui, name, f.hardcopy, steady) {
            f.hardcopy = h;
            self.exec_command("object.set", serde_json::json!({ "kind": Kind::Scene, "name": name, "object": sc }), false);
        }
        ui.separator();
    }

    fn colorbar(&self, ui: &mut egui::Ui) {
        // (a plume may be faster than the wind: the run knows by how much)
        let umax = self.session.run.as_ref().map_or(1.6 * self.session.case.tunnel.speed, |r| r.spec.opts.picture_top());
        ui.horizontal(|ui| {
            ui.label("Velocity magnitude [m/s]");
            ui.label("0");
            let (rect, _) = ui.allocate_exact_size(egui::vec2(260.0, 14.0), egui::Sense::hover());
            let steps = 64;
            for k in 0..steps {
                let t = k as f32 / (steps - 1) as f32;
                let c = fluidcraft::output::sequential(t);
                let x0 = rect.left() + rect.width() * k as f32 / steps as f32;
                let x1 = rect.left() + rect.width() * (k + 1) as f32 / steps as f32;
                ui.painter().rect_filled(egui::Rect::from_x_y_ranges(x0..=x1, rect.y_range()), 0.0, Color32::from_rgb(c[0], c[1], c[2]));
            }
            ui.label(format!("{umax:.3}"));
        });
    }

    /// What the 3D views highlight: the surfaces a panel's list has the mouse over, else what is
    /// selected in the tree (all of the nodes selected together).
    fn highlight(&self) -> crate::pick::Highlight {
        self.panel_hover.clone().unwrap_or_else(|| crate::pick::of_selection(&self.selected, &self.selection, &self.session.case))
    }

    fn view(&mut self, ui: &mut egui::Ui, n: &NodeId) {
        match n {
            NodeId::Obj(Kind::Scene, name) => {
                let Some(sc) = self.session.case.scenes.by_name(name) else {
                    return;
                };
                // field scenes show the highlight over their pictures too
                self.field_views.highlight = self.highlight().in_field_scenes(&self.session.case);
                match sc.kind.clone() {
                    SceneKind::Geometry => {
                        // the picked mesh's wake refinement or refinement zone, see-through, in
                        // the part's units; a physics zone it highlights like a derived part
                        let zone = matches!(self.selected, NodeId::Setup(crate::setuptree::SetupNode::Zone(..)));
                        let preview = self.picked_preview().filter(|_| !zone).map(|(_, p)| p.scaled(self.session.case.tunnel.scale));
                        match (&mut self.part, &self.part_shown) {
                            // on the GPU when there is one, else painted on the CPU
                            (Some(v), Some(shown)) => {
                                let hl = self.panel_hover.clone().unwrap_or_else(|| crate::pick::of_selection(&self.selected, &self.selection, &self.session.case));
                                match self.views3d.geometry(ui, shown, &hl, &self.session.case, preview.as_ref()) {
                                    Some(g) => self.geometry_pick(ui, g),
                                    None => {
                                        let picked: Vec<bool> = shown.names(&self.session.case).iter().map(|n| hl.takes(n)).collect();
                                        let around = (!self.session.case.fluid_inside(), crate::views3d::wind(&self.session.case));
                                        v.ui(ui, around, hl.sides_only(), &picked, preview.as_ref());
                                    }
                                }
                            }
                            _ => {
                                crate::theme::paint_ground(ui.painter(), ui.available_rect_before_wrap(), ui.visuals());
                                let mesh = crate::setuptree::mesh_without_a_part(&self.session.case).filter(|_| self.part.is_none()).map(String::from);
                                match mesh {
                                    Some(m) => {
                                        let show = ui.vertical_centered(|ui| {
                                            ui.add_space(ui.available_height() * 0.4);
                                            ui.weak(format!("No part is needed: the case runs on the mesh \"{m}\"."));
                                            ui.add_enabled(!self.running(), egui::Button::new("Show the mesh")).clicked()
                                        });
                                        if show.inner {
                                            let ctx = ui.ctx().clone();
                                            self.command(&ctx, Command::GenerateMesh(m));
                                        }
                                    }
                                    None => {
                                        ui.centered_and_justified(|ui| {
                                            ui.weak("Press Import part (or right-click Parts, then Import part…), or drop an STL, 3MF or STEP file on the window.")
                                        });
                                    }
                                }
                            }
                        }
                    }
                    k @ (SceneKind::VelocityHorizontal | SceneKind::VelocityVertical) => {
                        self.time_bar(ui);
                        let tex = if k == SceneKind::VelocityVertical { self.slice_xz.clone() } else { self.slice_xy.clone() };
                        let running = self.running();
                        // the plane as a field scene (part, axes, colour scale), from any solver's
                        // fields: a finite-volume run live or finished, a lattice run's last
                        // fields, or the solution saved with an opened case
                        let plane =
                            self.field_views.fields.as_ref().and_then(|set| fluidcraft_api::scenes::velocity_plane(&k, set, self.session.case.fluid_inside(), self.part_metres()));
                        match (tex.filter(|_| plane.is_none()), plane, &self.run) {
                            // a running lattice case: its quick live picture of the plane
                            (Some(t), _, _) => {
                                self.colorbar(ui);
                                if running {
                                    ui.weak("Flat live picture while the case runs; the 3D scene, with the part and a colour scale fitted to the plane, shows when it ends. To turn it in 3D while it runs or move the plane: select the scene and press Make it an editable 3D scene.");
                                }
                                let [w, h] = t.size();
                                let avail = ui.available_size();
                                let s = (avail.x / w as f32).min(avail.y / h as f32);
                                ui.centered_and_justified(|ui| ui.add(egui::Image::new((t.id(), egui::vec2(w as f32 * s, h as f32 * s)))));
                            }
                            (None, Some(f), _) => {
                                self.scene_extras();
                                let asked = self.field_views.ui(ui, &self.session.case, name, &f, running, self.session.opened.is_some());
                                self.commands(ui.ctx(), asked);
                            }
                            (None, None, _) if self.field_views.fields.is_some() => {
                                ui.centered_and_justified(|ui| ui.weak("The solution has no cells to cut a plane through."));
                            }
                            (None, None, Some(r)) => {
                                let text = if running { "The plane appears with the first fields from the run.".to_string() } else { r.summary.clone() };
                                ui.centered_and_justified(|ui| ui.weak(text));
                            }
                            (None, None, None) => {
                                ui.centered_and_justified(|ui| ui.weak("Run the case to see the flow here."));
                            }
                        }
                    }
                    SceneKind::Mesh { mesh, also } => self.mesh_view(ui, name, &mesh, &also),
                    SceneKind::Field(f) => {
                        self.time_bar(ui);
                        let running = self.running();
                        self.mesh_fields_before_run();
                        self.scene_extras();
                        let asked = self.field_views.ui(ui, &self.session.case, name, &f, running, self.session.opened.is_some());
                        self.commands(ui.ctx(), asked);
                    }
                }
            }
            NodeId::Obj(Kind::Monitor, name) => self.monitor_view(ui, name),
            NodeId::Obj(Kind::Table, name) => self.table_view(ui, name),
            NodeId::RenderTest => self.views3d.render_test(ui),
            NodeId::ReportValues => self.report_values_view(ui),
            NodeId::Runs => self.runs_view(ui),
            NodeId::Study => self.study_view(ui),
            NodeId::Table(folder) => self.folder_table_view(ui, folder),
            _ => {}
        }
    }

    /// A folder's objects in one table ([`crate::foldertable`]); what is set there runs as one
    /// step.
    fn folder_table_view(&mut self, ui: &mut egui::Ui, folder: &str) {
        let running = self.running();
        match crate::foldertable::show(ui, &self.session, folder, &self.selected, running) {
            Some(crate::foldertable::Act::Select(n)) => {
                self.show_properties(n);
            }
            Some(crate::foldertable::Act::Run(steps, label)) => {
                match steps.as_slice() {
                    [one] => self.exec_command(one["command"].as_str().unwrap_or_default(), one["params"].clone(), false),
                    _ => self.exec_command("case.batch", serde_json::json!({ "commands": steps, "label": label }), false),
                }
                self.note(format!("{label}{}", crate::undo::hint(&self.session)));
            }
            Some(crate::foldertable::Act::Note(m)) => self.note(m),
            None => {}
        }
    }

    /// Pick in the geometry scene: the label beside the mouse says what it is on, a click (no
    /// drag) selects the node it belongs to ([`crate::pick::owner`]) and a right-click opens that
    /// node's menu.
    fn geometry_pick(&mut self, ui: &mut egui::Ui, g: crate::views3d::GeometryView) {
        let case = &self.session.case;
        let owner = g.hover.as_ref().and_then(|h| crate::pick::owner(h, case));
        if let (Some(h), Some(p)) = (&g.hover, g.resp.hover_pos()) {
            if !g.resp.dragged() {
                crate::views3d::hover_label(ui, g.resp.rect, p, &crate::pick::hover_text(h, case));
            }
        }
        if g.resp.secondary_clicked() {
            self.view_menu = owner.clone().map(|n| (n, g.hover.as_ref().and_then(crate::pick::surface)));
        }
        let mut out = vec![];
        let st = crate::nodeactions::state(self.running(), self.part.is_some());
        g.resp.context_menu(|ui| match &self.view_menu {
            Some((n, surface)) if n.exists(case) => {
                if let Some(s) = surface {
                    crate::nodeactions::surface_first(ui, case, n, s, st, &mut out);
                }
                crate::nodeactions::menu(ui, case, n, st, &mut out, &mut crate::nodeactions::none)
            }
            _ => ui.close(),
        });
        let ctx = ui.ctx().clone();
        if g.resp.clicked() {
            if let Some(n) = owner {
                self.select_from_view(&ctx, n);
            }
        }
        for c in out {
            self.command(&ctx, c);
        }
    }

    /// Do what a view's menus asked for (a pin's Create point probe report, ...).
    /// The live values of the moment the fields show (for the texts of annotations) and the
    /// setup's symmetry planes (for Mirror at symmetry boundaries), made again when the fields,
    /// the reports or the case's symmetry change.
    fn scene_extras(&mut self) {
        let Some(set) = self.field_views.fields.clone() else { return };
        let case = &self.session.case;
        let key = format!("{}|{}|{:?}|{}", set.revision, case.reports.len(), fluidcraft_api::scenes::symmetry_sides(case), self.running());
        if self.field_views.extras_are(&key) {
            return;
        }
        let live = fluidcraft_api::scenes::live_values(&self.session, &set, None);
        let symmetry = fluidcraft_api::scenes::symmetry_mirrors(case, &set);
        self.field_views.set_extras(key, live, symmetry);
    }

    fn commands(&mut self, ctx: &egui::Context, asked: Vec<Command>) {
        let ctx = ctx.clone();
        for c in asked {
            self.command(&ctx, c);
        }
    }

    /// Select `n`, picked in a 3D view, as a click in the tree would, and show it there: its
    /// folders open and the tree scrolls to it. The one way a view selects ("Pick"). With Ctrl
    /// (⌘ on a Mac) held, `n` is added to the nodes selected together, or taken away, as a
    /// Ctrl+click in the tree does.
    fn select_from_view(&mut self, ctx: &egui::Context, n: NodeId) {
        self.tree_filter.open_to(ctx, &n);
        let add = ctx.input(|i| i.modifiers.command && !i.modifiers.shift) && crate::selection::folder(&n).is_some();
        if add {
            self.select_toggle(n);
        } else {
            self.select_node(n);
        }
        self.reveal = true;
    }

    /// Show in the field scenes the flow run `run` ended with: the session's own, or the last
    /// moment that a stored one saved.
    fn show_flow_of(&mut self, ctx: &egui::Context, run: u32) {
        if self.session.run.is_some() && self.session.run_number() == u64::from(run) {
            self.session.opened = None;
            self.show_own_fields();
        } else if let Err(e) = self.states.open_run(ctx, &self.session, run) {
            self.error(format!("run {run} has no flow to show: {e}"));
            return;
        }
        self.show_live_scene();
    }

    /// Open the scene that shows the flow of a run best.
    fn show_live_scene(&mut self) {
        if let Some(sc) = fluidcraft_api::scenes::live_scene(&self.session.case, self.session.part.as_ref().map(|p| p.size)) {
            self.open_tab(NodeId::obj(Kind::Scene, &sc.name));
        }
    }

    /// The Runs tab ([`crate::runs`]).
    fn runs_view(&mut self, ui: &mut egui::Ui) {
        use crate::runs::Ask;
        match self.runs.show(ui, &self.session) {
            Some(Ask::Flow(n)) => self.show_flow_of(ui.ctx(), n),
            Some(Ask::SetUp(n)) => self.set_up_of(n),
            Some(Ask::Folder(d)) => open_in_browser(&d),
            Some(Ask::Study) => self.open_tab(NodeId::Study),
            Some(Ask::Copied(n)) => self.copied_runs(n),
            None => {}
        }
    }

    /// Give the case the set-up that run `run` of it had.
    fn set_up_of(&mut self, run: u32) {
        match self.exec("version.restore", serde_json::json!({ "name": format!("run {run}") })) {
            Ok(r) => {
                self.after_agent();
                self.notes(&r);
                self.info(format!("the case has the set-up of run {run}{}", crate::undo::hint(&self.session)));
            }
            Err(e) => self.error(e),
        }
    }

    fn copied_runs(&mut self, n: usize) {
        self.info(format!("copied the table of {n} run{}", if n == 1 { "" } else { "s" }));
    }

    /// The Study tab ([`crate::study`]).
    fn study_view(&mut self, ui: &mut egui::Ui) {
        use crate::study::Ask;
        match self.study.show(ui, &mut self.session) {
            Some(Ask::Start(p)) => self.start_study(p),
            Some(Ask::Longer(l)) => {
                let Some(again) = self.session.study.as_ref().map(|h| h.progress(|p| p.spec.given())) else { return };
                if let Err(e) = self.exec("object.set", serde_json::json!({"kind": "stop", "name": l.criterion.name, "object": l.criterion})) {
                    return self.error(e);
                }
                self.info(format!("{}: {} → {}{}", l.criterion.name, l.was, l.to, crate::undo::hint(&self.session)));
                self.start_study(again);
            }
            Some(Ask::Again) => {
                if let Some(again) = self.session.study.as_ref().map(|h| h.progress(|p| p.spec.given())) {
                    self.start_study(again);
                }
            }
            // (without waiting for the run to end, as study.stop does)
            Some(Ask::Stop) => {
                if let Some(h) = &self.session.study {
                    h.stop();
                }
            }
            Some(Ask::Flow(n)) => self.show_flow_of(ui.ctx(), n),
            Some(Ask::SetUp(n)) => self.set_up_of(n),
            Some(Ask::Folder(d)) => open_in_browser(&d),
            Some(Ask::Report(path)) => match self.exec("study.report", serde_json::json!({ "path": path })) {
                Ok(_) => {
                    self.info(format!("wrote {}", path.display()));
                    open_in_browser(&path);
                }
                Err(e) => self.error(e),
            },
            Some(Ask::Copied(n)) => self.copied_runs(n),
            None => {}
        }
    }

    fn start_study(&mut self, p: serde_json::Value) {
        match self.exec("study.start", p) {
            Ok(r) => self.info(crate::study::started(&r)),
            Err(e) => self.error(e),
        }
    }

    /// The studies once a frame, also with their tab or window closed: say when one has ended.
    fn watch_study(&mut self, ctx: &egui::Context) {
        use crate::notice::Source;
        self.session.find_study();
        let running = self.session.study.as_ref().filter(|h| h.running()).map(|h| h.id());
        let before = std::mem::replace(&mut self.study_ran, running);
        if running.is_some() && running != before {
            self.notices.study_began();
        }
        if let Some(h) = self.session.study.as_ref().filter(|h| running.is_none() && before == Some(h.id())) {
            let (name, state, failed, done) = h.progress(|p| (p.spec.name.clone(), p.state.clone(), p.outcomes.iter().filter(|o| o.error.is_some()).count(), p.outcomes.len()));
            let found = self.session.study_to_read().and_then(|p| crate::study::found(&p));
            self.study_ended(ctx, Source::Study, (&name, &state), "run", (done, failed), found);
        }
        let running = self.session.wind_comfort.as_ref().is_some_and(|h| h.running());
        let before = std::mem::replace(&mut self.wind_comfort_ran, running);
        if running && !before {
            self.notices.study_began();
        }
        if let Some(h) = self.session.wind_comfort.as_ref().filter(|_| before && !running) {
            let (state, failed, done) = h.progress(|p| (p.state, p.ended.iter().flatten().count(), p.ended.len()));
            self.study_ended(ctx, Source::WindComfort, ("Wind comfort", state), "direction", (done, failed), None);
        }
    }

    /// Say how the study `name` ended: `done` of its runs were made, `failed` of them without an answer. One that was not
    /// stopped has a notice too, with what it `found`.
    fn study_ended(&mut self, ctx: &egui::Context, source: crate::notice::Source, (name, state): (&str, &str), run: &str, (done, failed): (usize, usize), found: Option<String>) {
        let not = if failed > 0 { format!(", {failed} of which failed") } else { String::new() };
        let how_many = format!("{done} {run}{}{not}", if done == 1 { "" } else { "s" });
        let line = format!("{name}: {state} after {how_many}");
        if failed > 0 {
            self.error(line);
        } else {
            self.note(line);
        }
        if state != "stopped" {
            let detail = found.map_or_else(|| format!("{how_many}."), |f| format!("{how_many}. {f}"));
            self.notices.push(ctx, crate::notice::Notice { title: format!("{name} {state}"), detail, failed: failed > 0, source });
        }
    }

    /// The Report values tab: a row per report with its latest value, the mean, minimum and
    /// maximum over the last quarter of the run, unit, samples, source and a coefficient's
    /// reference values: the table report.get gives, updated as the run goes.
    fn report_values_view(&mut self, ui: &mut egui::Ui) {
        use fluidcraft_api::report_table::{in_words, number, on_its_way, reference_words, text, trend_words};
        // (the file's columns, with what a value has come to beside it: at the end of the line it is out of view)
        const HEADINGS: [&str; 10] = ["Report", "Latest", "Mean", "Minimum", "Maximum", "Unit", "At the end of the run", "Samples", "Source", "Reference values"];
        let rows = self.answers.rows.clone();
        // where the values come from: the session's run, or a case opened again's newest stored run
        let stored = self.stored.get().filter(|_| self.session.run.is_none());
        let at = match stored {
            Some(st) => st.samples.last().map(|x| (x.step, x.time)),
            None => self.session.run.as_ref().and_then(|r| r.progress(|p| p.samples.last().map(|x| (x.step, x.time)))),
        };
        let label = match stored {
            Some(st) => format!("run {} ({})", st.manifest.run, crate::stored::StoredRuns::when(st)),
            None => fluidcraft_api::report_table::run_label(&self.session),
        };
        let has_run = self.session.run.is_some() || stored.is_some();
        let going = self.running();
        ui.horizontal(|ui| {
            let copy = ui.add_enabled(!rows.is_empty(), egui::Button::new("Copy")).on_hover_text("Copy the table, tab-separated: it pastes into a spreadsheet as rows and columns");
            if copy.clicked() {
                ui.ctx().copy_text(text(&rows, '\t'));
                self.info(format!("copied the values of {} report{}", rows.len(), if rows.len() == 1 { "" } else { "s" }));
            }
            let export = ui.add_enabled(!rows.is_empty(), egui::Button::new("Export CSV…")).on_hover_text("Write the table to a CSV file, a line per report");
            if export.clicked() {
                if let Some(p) = rfd::FileDialog::new().add_filter("CSV", &["csv"]).set_file_name("report values.csv").save_file() {
                    match self.exec("report.export", serde_json::json!({ "path": p })) {
                        Ok(_) => self.info(format!("report values written to {}", p.display())),
                        Err(e) => self.error(e),
                    }
                }
            }
        });
        let caption = match at {
            // a steady run counts iterations: its "time" is their count, not seconds
            Some((step, _)) if self.plotted_kind() == RunKind::Steady => format!("Latest values from {label} at iteration {step}; mean, minimum and maximum over the last quarter of the run (or a report's Average over window)."),
            Some((step, time)) => format!("Latest values from {label} at step {step} (t = {} s); mean, minimum and maximum over the last quarter of the run (or a report's Average over window).", number(time)),
            None if has_run => "The run has no values yet.".to_string(),
            None => "No run yet: only reports that need no run (frontal areas) have values.".to_string(),
        };
        // a line of its own, so that it wraps in a narrow view instead of running off its edge
        ui.weak(caption);
        ui.separator();
        if rows.is_empty() {
            ui.centered_and_justified(|ui| ui.weak("No reports: right-click Reports, then New report."));
            return;
        }
        let mut pick = None;
        egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
            egui::Grid::new("report-values").striped(true).num_columns(HEADINGS.len()).spacing([18.0, 4.0]).show(ui, |ui| {
                for h in HEADINGS {
                    ui.strong(h);
                }
                ui.end_row();
                for r in &rows {
                    let node = NodeId::obj(Kind::Report, &r.name);
                    // a surface of a report with a value for each, under it with its share of the total
                    let parent = self.session.case.reports.iter().filter(|p| p.per_surface).find_map(|p| r.name.strip_prefix(&format!("{}: ", p.name)).map(|s| (p.name.as_str(), s)));
                    // a surface the run gave no value on (a tunnel side that is not a wall) is no row; before a run
                    // the tunnel's sides are left out as well, since only the walls among them get a value
                    let empty = r.latest.is_none() && r.pending.is_none();
                    if parent.is_some_and(|(_, surface)| empty && (has_run || surface.starts_with("domain/"))) {
                        continue;
                    }
                    match parent {
                        Some((total, surface)) => {
                            let of = rows.iter().find(|x| x.name == total).and_then(|x| x.latest);
                            // (what rounds to nothing has no sign)
                            let percent = |v: f64, t: f64| Some(100.0 * v / t).filter(|p| p.abs() >= 0.05).unwrap_or(0.0);
                            let share = r.latest.zip(of).filter(|(_, t)| *t != 0.0).map(|(v, t)| format!("  ({:.1} %)", percent(v, t))).unwrap_or_default();
                            ui.label(format!("      {surface}{share}")).on_hover_text(format!("The part of {total} on this surface, and its share of the total"));
                        }
                        None => {
                            if ui.selectable_label(self.selected == node, &r.name).clicked() {
                                pick = Some(node);
                            }
                        }
                    }
                    for v in [r.latest, r.mean, r.min, r.max] {
                        match v {
                            Some(v) => ui.monospace(number(r.read(v))).on_hover_text(format!("{v}")),
                            None => ui.weak("–"),
                        };
                    }
                    ui.label(&r.unit);
                    match r.trend {
                        Some(_) if !going && on_its_way(r) => ui.colored_label(crate::preflight::warning_text(ui), trend_words(r)).on_hover_text(in_words(r, going)),
                        Some(_) => ui.label(trend_words(r)).on_hover_text(in_words(r, going)),
                        None if r.made_after => ui.weak(trend_words(r)).on_hover_text(in_words(r, going)),
                        None => ui.weak(""),
                    };
                    match r.samples {
                        0 => ui.weak("–"),
                        n => ui.monospace(n.to_string()).on_hover_text("samples in the last quarter of the run"),
                    };
                    match r.pending {
                        Some(p) => ui.weak(p).on_hover_text(pending_hint(p)),
                        None => ui.label(&r.source),
                    };
                    match &r.reference {
                        Some(rv) => ui.label(reference_words(rv)),
                        None => ui.weak(""),
                    };
                    ui.end_row();
                }
            });
        });
        if let Some(n) = pick {
            self.show_properties(n);
        }
    }

    /// Plot `m` from the run Studio shows, as plot.render draws it (and the initialisation's
    /// samples, for a plot against time); an XY plot from the fields the scenes show.
    fn studio_plot(&mut self, m: &fluidcraft::case::Monitor) -> (fluidcraft_report::model::Plot, Option<fluidcraft_report::model::Plot>) {
        if m.xy.is_some() {
            return (self.xy_plots.plot(&self.session, &mut self.field_views, m).0, None);
        }
        if m.histogram.is_some() {
            return (self.xy_plots.histogram(&self.session, &self.field_views, m).0, None);
        }
        let case = &self.session.case;
        let now = self.session.report_context();
        // a steady run's plots count iterations
        let kind = self.plotted_kind();
        match &self.run {
            Some(run) => {
                let ctx = fluidcraft_api::report_table::context_for(&case.reports, run.ctx, now);
                let case = &self.session.case_of_run();
                let plot = fluidcraft_api::plots::monitor_plot(case, m, kind, &run.samples, ctx.as_ref(), &run.residuals);
                let in_time = m.x_axis == XAxis::Time && kind != RunKind::Steady;
                let pre = (in_time && !m.residuals && !run.pre_samples.is_empty()).then(|| fluidcraft_api::plots::monitor_plot(case, m, kind, &run.pre_samples, ctx.as_ref(), &[]));
                (plot, pre)
            }
            // a case opened again: its newest stored run, with its reports as they are now
            None => match self.stored.get() {
                Some(st) => {
                    let ctx = fluidcraft_api::report_table::context_for(&case.reports, st.ctx, now);
                    (fluidcraft_api::plots::monitor_plot(&case.as_run(&st.case), m, kind, &st.samples, ctx.as_ref(), &st.residuals), None)
                }
                None => (fluidcraft_api::plots::monitor_plot(case, m, kind, &[], now.as_ref(), &[]), None),
            },
        }
    }

    /// A plot tab: its values, a toolbar (Save picture, Export data, Copy data, Data table), the
    /// plot in its style and, on a right-click, the same and Lock this range, Log scale and Show
    /// the last 1000 steps.
    fn monitor_view(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(m) = self.session.case.monitors.by_name(name).cloned() else {
            return;
        };
        let (plot, pre) = self.studio_plot(&m);
        let kind = self.plotted_kind();
        // a steady run's residual limits, as dashed lines across a residual plot that shows the
        // residuals as the limits read them (as the case's residual plot does)
        let limits: Vec<(String, f64)> = if m.residuals && kind == RunKind::Steady && m.normalisation == self.session.case.residual_normalisation() {
            let on = self.session.case.stopping.iter().filter(|c| c.enabled);
            on.filter_map(|c| match c.kind {
                StopKind::Residual { below, .. } if below > 0.0 => Some((c.name.clone(), below)),
                _ => None,
            })
            .collect()
        } else {
            vec![]
        };
        let mut act = None;
        ui.horizontal_wrapped(|ui| {
            if ui.button("Save picture…").on_hover_text("Save the plot as a PNG or SVG picture, as agents and the HTML report draw it").clicked() {
                act = Some(PlotAct::SavePicture);
            }
            if ui.button("Export data (CSV)…").on_hover_text("Write the plotted data to a CSV file: a column for the horizontal axis and one per series, headed with their units").clicked() {
                act = Some(PlotAct::ExportData);
            }
            if ui.button("Copy data").on_hover_text("Copy the plotted data, tab-separated with units in the headings (\"Drag force [N]\"): it pastes into a spreadsheet").clicked() {
                act = Some(PlotAct::CopyData);
            }
            if ui.button("Data table").on_hover_text("The plotted data as a table (STAR-CCM+: Tabulate)").clicked() {
                act = Some(PlotAct::Table);
            }
            ui.separator();
            if m.residuals {
                if let Some(last) = self.run.as_ref().map_or_else(|| self.stored.get().and_then(|st| st.residuals.last()), |r| r.residuals.last()) {
                    let what = match kind {
                        RunKind::Lattice => {
                            "How much the flow still changes from one step to the next, per equation. A steady flow is converged when the \
                             curves have dropped several orders and level off; an unsteady flow (vortex shedding, turbulence) levels off \
                             higher, and its forces tell more."
                        }
                        RunKind::Steady => {
                            "How far each equation is from balance after an iteration. The run is converged when the curves have dropped \
                             several orders and level off, and its reports have settled; a dashed line marks a residual limit the run stops \
                             at, on a plot that shows the residuals as the limit reads them."
                        }
                        RunKind::Transient => {
                            "How far each equation is from balance at the end of each time step. A run in time does not converge as a whole: \
                             each time step's inner iterations bring them down (see Inner residuals below), and the forces tell more."
                        }
                    };
                    let tip = format!("{what} Shown: {}. Click a name in the legend to hide or show its curve.", m.normalisation.describe());
                    for r in last.shown(m.normalisation) {
                        ui.label(format!("{}: {:.2e}   ", r.field, r.value)).on_hover_text(&tip);
                    }
                }
            } else {
                for r in m.reports.iter().filter_map(|r| self.session.case.reports.by_name(r)) {
                    let Some(row) = self.report_row(r) else { continue };
                    let told = |v: f64| format!("{} {}", fluidcraft_api::report_table::number(row.read(v)), row.unit).trim_end().to_string();
                    match (row.latest, row.mean, row.pending) {
                        (Some(now), Some(mean), _) => ui.label(format!("{}: {}, mean of last quarter {}   ", r.name, told(now), told(mean))),
                        // added while the run goes: its curve starts later
                        (None, _, Some(p)) => ui.weak(format!("{}: {p}   ", r.name)).on_hover_text(pending_hint(p)),
                        _ => continue,
                    };
                }
            }
        });
        // a case opened again: the stored run its curves come from
        if let Some(st) = self.stored.get().filter(|_| self.run.is_none() && m.xy.is_none()) {
            ui.weak(crate::stored::StoredRuns::label(st)).on_hover_text(format!(
                "A stored run: the newest run of this case, read back from its folder ({}). Plots and Report values show it until the case runs again.",
                st.dir.display()
            ));
        }
        let empty = plot.series.iter().all(|s| s.x.is_empty());
        // what an XY plot could not draw
        let notes = if m.xy.is_some() {
            self.xy_plots.plot(&self.session, &mut self.field_views, &m).1
        } else if m.histogram.is_some() {
            self.xy_plots.histogram(&self.session, &self.field_views, &m).1
        } else {
            vec![]
        };
        for n in &notes {
            ui.weak(n);
        }
        if let Some(xy) = m.xy.as_ref().filter(|_| empty && notes.is_empty()) {
            ui.weak(if xy.parts.is_empty() {
                "No parts in this plot: pick line probes, section planes or boundaries in its panel."
            } else if xy.fields.is_empty() {
                "No fields in this plot: add one in its panel."
            } else {
                "Run the case to see the plot."
            });
        } else if empty && m.xy.is_none() && m.histogram.is_none() {
            let why = match (&self.run, m.residuals, m.reports.is_empty()) {
                (_, false, true) => "No reports in this plot: right-click it, then Reports shown.".to_string(),
                // a case opened again shows its newest stored run
                (None, residuals, _) => match self.stored.get() {
                    Some(st) if residuals => format!("Run {} kept no residuals (runs keep them from FluidCraft 0.10 on): run the case to see them.", st.manifest.run),
                    Some(st) => format!("Run {} has no values of these reports: run the case to see them.", st.manifest.run),
                    None => "Run the case to see the plot.".to_string(),
                },
                (Some(_), true, _) => match kind {
                    RunKind::Lattice => "The first residuals appear after about 32 steps.",
                    RunKind::Steady => "The residuals appear from the first iteration on.",
                    RunKind::Transient => "The residuals appear from the first time step on.",
                }
                .to_string(),
                (Some(r), ..) => r.summary.clone(),
            };
            ui.weak(why);
        }
        let shown = crate::plotview::draw(ui, name, &plot, pre.as_ref(), &limits, false);
        let bounds = shown.inner.bounds;
        let locked = plot.style.x.locked() || plot.style.y.locked();
        shown.response.context_menu(|ui| {
            if ui.button("Show data table").clicked() {
                act = Some(PlotAct::Table);
            }
            ui.separator();
            if locked {
                if ui.button("Unlock the range").on_hover_text("The range follows the data again").clicked() {
                    act = Some(PlotAct::Unlock);
                }
            } else if ui.button("Lock this range").on_hover_text("Keep the horizontal and first axis ranges in view now, whatever the run does next").clicked() {
                act = Some(PlotAct::Lock);
            }
            let mut log = plot.style.y.log;
            if ui.checkbox(&mut log, "Log scale").on_hover_text("A logarithmic first axis").clicked() {
                act = Some(PlotAct::Log(log));
            }
            match plot.style.x.window {
                Some(_) => {
                    if ui.button("Show the whole run").clicked() {
                        act = Some(PlotAct::Window(None));
                    }
                }
                // an XY plot's horizontal axis is a length, not the run
                None if m.xy.is_some() || m.histogram.is_some() => {}
                None => {
                    if ui.add_enabled(!empty, egui::Button::new("Show the last 1000 steps")).on_hover_text("A sliding window: the plot follows the run").clicked() {
                        act = Some(PlotAct::Window(Some(1000)));
                    }
                }
            }
            ui.separator();
            if ui.button("Save picture…").clicked() {
                act = Some(PlotAct::SavePicture);
            }
            if ui.button("Export data (CSV)…").clicked() {
                act = Some(PlotAct::ExportData);
            }
            if ui.button("Copy data").clicked() {
                act = Some(PlotAct::CopyData);
            }
        });
        let Some(act) = act else { return };
        let mut style = m.style.clone();
        match act {
            PlotAct::SavePicture => {
                let px = shown.response.rect.size() * ui.ctx().pixels_per_point();
                let (w, h) = ((px.x.round() as u32).clamp(64, 4096), (px.y.round() as u32).clamp(64, 4096));
                if let Some(p) = rfd::FileDialog::new().add_filter("PNG picture", &["png"]).add_filter("SVG picture", &["svg"]).set_file_name(format!("{name}.png")).save_file() {
                    match self.exec("plot.export", serde_json::json!({ "name": name, "path": p, "width": w, "height": h })) {
                        Ok(_) => self.info(format!("plot \"{name}\" saved to {}", p.display())),
                        Err(e) => self.error(e),
                    }
                }
                return;
            }
            PlotAct::ExportData => {
                if let Some(p) = rfd::FileDialog::new().add_filter("CSV", &["csv"]).set_file_name(format!("{name}.csv")).save_file() {
                    match self.exec("plot.export", serde_json::json!({ "name": name, "path": p, "format": "csv" })) {
                        Ok(r) => self.info(format!("{} rows of plot \"{name}\" written to {}", r["rows"], p.display())),
                        Err(e) => self.error(e),
                    }
                }
                return;
            }
            PlotAct::CopyData => {
                ui.ctx().copy_text(fluidcraft_report::plot::data_text(&plot, '\t'));
                self.info(format!("copied the data of plot \"{name}\" (tab-separated)"));
                return;
            }
            PlotAct::Table => {
                self.data_table = Some(name.to_string());
                return;
            }
            PlotAct::Lock => {
                let ((x0, x1), (y0, y1)) = crate::plotview::view_range(&plot, &bounds);
                (style.x.min, style.x.max, style.x.window) = (Some(x0), Some(x1), None);
                (style.y.min, style.y.max) = (Some(y0.min(y1)), Some(y0.max(y1)));
            }
            PlotAct::Unlock => {
                (style.x.min, style.x.max, style.y.min, style.y.max) = (None, None, None, None);
            }
            PlotAct::Log(on) => {
                style.y.log = on;
                // a range locked at zero or below has no place on a log scale
                if on && (style.y.min.is_some_and(|v| v <= 0.0) || style.y.max.is_some_and(|v| v <= 0.0)) {
                    (style.y.min, style.y.max) = (None, None);
                }
            }
            PlotAct::Window(steps) => {
                style.x.window = steps.map(|n| self.steps_window(&m, n));
                if steps.is_some() {
                    (style.x.min, style.x.max) = (None, None);
                }
            }
        }
        self.set_plot_style(name, style);
    }

    /// The sliding window that shows the last `n` steps of plot `m`: steps, or the physical time
    /// they take now.
    fn steps_window(&self, m: &fluidcraft::case::Monitor, n: usize) -> f64 {
        if m.x_axis == XAxis::Step {
            return n as f64;
        }
        let samples = match self.run.as_ref() {
            Some(r) => r.samples.as_slice(),
            None => self.stored.get().map_or(&[][..], |st| st.samples.as_slice()),
        };
        match (samples.first(), samples.last()) {
            (Some(a), Some(b)) if b.step > a.step => n as f64 * (b.time - a.time) / (b.step - a.step) as f64,
            _ => 1.0,
        }
    }

    /// Set a plot's style through the command layer (object.set): one undo step.
    fn set_plot_style(&mut self, name: &str, style: fluidcraft::case::PlotStyle) {
        let Some(mut m) = self.session.case.monitors.by_name(name).cloned() else { return };
        if m.style == style {
            return;
        }
        m.style = style;
        self.exec_command("object.set", serde_json::json!({ "kind": Kind::Monitor, "name": name, "object": m }), false);
    }

    /// The data table window of the plot it was opened for.
    fn data_table_window(&mut self, ctx: &egui::Context) {
        let Some(name) = self.data_table.clone() else { return };
        let Some(m) = self.session.case.monitors.by_name(&name).cloned() else {
            self.data_table = None;
            return;
        };
        let (plot, _) = self.studio_plot(&m);
        let mut open = true;
        let mut act = None;
        crate::modal::window(ctx, format!("Data table: {name}")).id(egui::Id::unique("plot data table")).open(&mut open).default_size([560.0, 420.0]).show(ctx, |ui| {
            ui.horizontal(|ui| {
                if ui.button("Copy").on_hover_text("Tab-separated, to paste into a spreadsheet").clicked() {
                    act = Some(PlotAct::CopyData);
                }
                if ui.button("Export CSV…").clicked() {
                    act = Some(PlotAct::ExportData);
                }
                let rows = plot.series.first().map_or(0, |s| s.x.len());
                ui.weak(format!("{rows} rows; full precision on hover, in a copy and in the CSV file"));
            });
            ui.separator();
            crate::plotview::data_table(ui, &plot);
        });
        if !open {
            self.data_table = None;
        }
        match act {
            Some(PlotAct::CopyData) => {
                ctx.copy_text(fluidcraft_report::plot::data_text(&plot, '\t'));
                self.info(format!("copied the data of plot \"{name}\" (tab-separated)"));
            }
            Some(PlotAct::ExportData) => {
                if let Some(p) = rfd::FileDialog::new().add_filter("CSV", &["csv"]).set_file_name(format!("{name}.csv")).save_file() {
                    match self.exec("plot.export", serde_json::json!({ "name": name, "path": p, "format": "csv" })) {
                        Ok(r) => self.info(format!("{} rows of plot \"{name}\" written to {}", r["rows"], p.display())),
                        Err(e) => self.error(e),
                    }
                }
            }
            _ => {}
        }
    }

    /// Print a report's value to the Output panel, as report.compute words it: "Drag force =
    /// 12.31 N (run 3, step 4000)".
    fn show_report_value(&mut self, name: &str) {
        match self.exec("report.compute", serde_json::json!({ "names": [name] })) {
            Ok(r) => {
                for l in r["lines"].as_array().into_iter().flatten().filter_map(|l| l.as_str()) {
                    self.info(l.to_string());
                }
            }
            Err(e) => self.error(e),
        }
    }

    fn output(&mut self, ui: &mut egui::Ui) {
        self.outlog.sync(&self.log);
        ui.horizontal(|ui| {
            ui.strong("Output");
            for f in crate::outlog::Filter::ALL {
                if ui.selectable_label(self.outlog.filter == f, f.label()).on_hover_text(f.tip()).clicked() {
                    self.outlog.filter = f;
                }
            }
            ui.separator();
            if ui.small_button("Clear").on_hover_text("Empty the window; nothing else changes").clicked() {
                self.outlog.clear(&self.log, self.run.as_ref().map(|r| (r.id, r.summary.as_str())));
            }
            if ui.small_button("Copy all").on_hover_text("Copy the lines shown, with their time stamps").clicked() {
                ui.ctx().copy_text(self.outlog.copy_all(&self.log));
            }
        });
        let mut pick = None;
        let mut fix = false;
        egui::ScrollArea::vertical().stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
            if let Some(r) = self.run.as_ref().filter(|r| self.outlog.shows_head((r.id, &r.summary))) {
                ui.monospace(&r.summary);
            }
            for (i, (err, m), meta) in self.outlog.visible(&self.log) {
                let at = meta.map(|m| format!("{} ", crate::outlog::stamp(m.at_s))).unwrap_or_default();
                let node = meta.and_then(|m| m.node.clone()).filter(|n| n.exists(&self.session.case));
                let text = RichText::new(format!("{at}{m}")).monospace();
                let text = if *err { text.color(Color32::from_rgb(200, 50, 40)) } else { text };
                let r = ui.add(egui::Label::new(text).sense(if node.is_some() { egui::Sense::click() } else { egui::Sense::hover() }));
                let r = if node.is_some() { r.on_hover_text("Click to select the node this line is about").on_hover_cursor(egui::CursorIcon::PointingHand) } else { r };
                if r.clicked() {
                    pick = node.clone();
                }
                r.context_menu(|ui| {
                    if ui.button("Copy line").clicked() {
                        ui.ctx().copy_text(self.outlog.line_text(i, &self.log));
                        ui.close();
                    }
                });
            }
            // the error that ended the run names a setting to change: one click does it and runs again
            if let Some(f) = self.run.as_ref().and_then(|r| r.fix.as_ref()) {
                if ui.button(&f.label).on_hover_text(format!("command {}", f.command)).clicked() {
                    fix = true;
                }
            }
        });
        if let Some(n) = pick {
            self.show_properties(n);
        }
        if fix {
            self.run_fix_and_again(&ui.ctx().clone());
        }
    }

    /// The fix the error of the run came with (a command on a setting), then a new run.
    fn run_fix_and_again(&mut self, ctx: &egui::Context) {
        let Some(f) = self.run.as_mut().and_then(|r| r.fix.take()) else { return };
        if self.fix(&f) {
            self.after_agent();
            self.start(ctx);
        }
    }

    /// The kind of run the plots show: the run's own once it has samples (a finite-volume run
    /// tells whether it is steady, the lattice tells nothing), else the case's.
    fn plotted_kind(&self) -> RunKind {
        match self.run.as_ref().filter(|r| !r.samples.is_empty()) {
            Some(r) => match r.status {
                Some(s) if s.steady() => RunKind::Steady,
                Some(_) => RunKind::Transient,
                None => RunKind::Lattice,
            },
            // a stored run's, from the case as it ran
            None => self.stored.get().map_or_else(|| self.session.case.solver.method.run_kind(), |st| st.case.solver.method.run_kind()),
        }
    }

    /// Whether plots count iterations: the run shown is a steady finite-volume run, or before a
    /// run has samples the case's run would be.
    fn steady_plots(&self) -> bool {
        self.plotted_kind() == RunKind::Steady
    }

    /// The meshes being made in the background, each with its stage, how far it is and Cancel;
    /// false when there are none.
    fn meshing_status(ui: &mut egui::Ui) -> bool {
        let jobs = fluidcraft_api::meshjob::all();
        for j in &jobs {
            let (_, f) = j.at();
            ui.add(egui::ProgressBar::new(f as f32).desired_width(120.0));
            status_label(ui, j.text(), "Meshing progress");
            let stop = ui
                .add_enabled(!j.cancelled(), egui::Button::new("Cancel"))
                .on_hover_text("Stop meshing: nothing is kept, and the case does not change. A run that waits for this mesh stops too")
                .on_disabled_hover_text("Stopping");
            if stop.clicked() {
                j.cancel();
            }
            ui.separator();
        }
        if !jobs.is_empty() {
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(250));
        }
        !jobs.is_empty()
    }

    /// The status bar's note ("Undo waits until the run stops"), for a few seconds.
    fn status_note(&mut self, ui: &mut egui::Ui) {
        const SHOWN: f32 = 8.0;
        let Some((m, at)) = &self.status_note else { return };
        let left = SHOWN - at.elapsed().as_secs_f32();
        if left <= 0.0 {
            self.status_note = None;
            return;
        }
        ui.separator();
        ui.label(RichText::new(m).color(ui.visuals().warn_fg_color));
        ui.ctx().request_repaint_after(std::time::Duration::from_secs_f32(left));
    }

    fn status_bar(&self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| match &self.run {
            None => {
                if !Self::meshing_status(ui) {
                    ui.weak(crate::study::in_a_line(&self.session).unwrap_or_else(|| "ready".into()));
                }
            }
            Some(r) => {
                let meshing = Self::meshing_status(ui);
                if r.ctx.is_none() {
                    // no step to count yet, or ever when it ended here
                    match &r.finished {
                        None if meshing => {}
                        None => {
                            ui.spinner();
                            ui.label("setting up the run");
                        }
                        Some((_, why)) if why == "error" => {
                            ui.weak("the run did not start: Output says why");
                        }
                        Some((_, why)) => {
                            ui.weak(format!("run {why}"));
                        }
                    }
                    return;
                }
                let step = if r.in_precursor { &r.pre_samples } else { &r.samples }.last().map_or(0, |s| s.step);
                if r.in_precursor {
                    ui.label("initialising (simplified model):");
                }
                // a steady finite-volume run counts iterations, one in time its time steps; the
                // lattice gives its speed in MLUPS
                let steady = r.status.is_some_and(|s| s.steady());
                let (what, term) = match r.status {
                    Some(_) if steady => ("iteration", "Iteration"),
                    Some(_) => ("time step", "Steps"),
                    None => ("step", "Steps"),
                };
                let counted = match r.last_step() {
                    Some(total) => {
                        let percent = (100 * step / total).min(100);
                        format!("{what} {step} / {total} ({percent} %)")
                    }
                    None => {
                        if r.finished.is_none() {
                            ui.spinner();
                        }
                        format!("{what} {step}")
                    }
                };
                status_label(ui, counted, term);
                if let (Some(s), false) = (r.samples.last(), steady) {
                    ui.label(format!("t = {:.4} s", s.time));
                }
                if let Some(s) = r.status {
                    if let Some(max) = s.courant_max {
                        let mean = s.courant_mean.map_or(String::new(), |m| format!("; the mean {m:.2}"));
                        let largest = match s.courant_away_from_walls {
                            Some(_) => {
                                format!("the largest of the cells away from walls in the latest time step; {max:.3} with the thin cells along walls, which the flow goes along")
                            }
                            None => "the largest of the cells in the latest time step".into(),
                        };
                        status_label(ui, format!("Courant {:.2}", s.limiting_courant().unwrap_or(max)), "Courant number").on_hover_text(format!("{largest}{mean}"));
                    }
                    if let Some(ico) = s.interface_courant {
                        status_label(ui, format!("Surface Courant {ico:.2}"), "Free-surface Courant number").on_hover_text("the largest of the cells at the free surface in the latest time step; best at 0.5 or less");
                    }
                    if let (Some(n), Some(max)) = (s.inner_iterations, s.max_inner_iterations) {
                        let words = if n == 1 { "inner iteration" } else { "inner iterations" };
                        status_label(ui, format!("{n} {words}"), "Inner iteration").on_hover_text(format!("in the latest time step, of at most {max}"));
                    }
                    if s.seconds_per_step > 0.0 {
                        status_label(ui, format!("{} per {what}", per_step(s.seconds_per_step)), "Time per iteration");
                    }
                    if let Some(b) = s.memory_bytes {
                        status_label(ui, memory(b), "Memory");
                    }
                } else if r.mlups > 0.0 {
                    ui.label(format!("{:.1} MLUPS", r.mlups));
                }
                if let (None, Some(total)) = (&r.finished, r.total) {
                    let done = step.saturating_sub(r.first_step);
                    if done > 0 && total > step {
                        let el = r.started.elapsed().as_secs_f64();
                        // one that ends when its answer has settled seldom takes all its steps
                        let about = if fluidcraft_api::cost::ends_sooner(&self.session.case) { "at most" } else { "about" };
                        ui.label(format!("{about} {} left", fmt_time(el / done as f64 * (total - step) as f64)));
                    }
                }
                ui.weak(&r.device);
                match &r.finished {
                    Some((true, _)) => ui.weak("stopped"),
                    Some((false, why)) => ui.weak(format!("finished: {why}")),
                    None => ui.weak("running"),
                };
            }
        });
    }
}

/// A field name in a property grid, with its glossary entry as help on hover.
/// The turbulence model and wall treatment of a finite-volume case, as rows of a grid (the
/// wall treatment only for RANS models, and only when there is a physics continuum). Returns
/// what was picked.
fn rans_rows(ui: &mut egui::Ui, model: RansModel, wall: Option<WallTreatment>) -> (Option<RansModel>, Option<WallTreatment>) {
    let mut m = model;
    field(ui, "Turbulence").on_hover_text(
        "The RANS model of the turbulence (STAR-CCM+: turbulence model of the physics continuum; Fluent: viscous model). \
         Each is checked on NASA's turbulent flat plate; see VALIDATION.md.",
    );
    egui::ComboBox::from_id_salt("rans_model").width(room(ui).min(260.0)).selected_text(m.label()).show_ui(ui, |ui| {
        for r in RansModel::ALL {
            ui.selectable_value(&mut m, r, r.label()).on_hover_text(explain(r.label()));
        }
    });
    ui.end_row();
    let mut picked_wall = None;
    if let Some(w) = wall.filter(|_| m != RansModel::Laminar) {
        let mut pick = w;
        field(ui, "Wall treatment").on_hover_text(explain("Wall treatment"));
        egui::ComboBox::from_id_salt("wall_treatment").width(room(ui).min(260.0)).selected_text(pick.label()).show_ui(ui, |ui| {
            for x in WallTreatment::ALL {
                ui.selectable_value(&mut pick, x, x.label()).on_hover_text(explain(x.label()));
            }
        });
        ui.end_row();
        picked_wall = (pick != w).then_some(pick);
    }
    ((m != model).then_some(m), picked_wall)
}

/// Who picked the turbulence model of a finite-volume case, as a grid row: FluidCraft (from the
/// flow regime) or you (locked), with a button that hands your pick back. Returns true when it
/// was pressed. No row for a case from before the automatic choice.
fn turbulence_choice_row(ui: &mut egui::Ui, choice: Option<&Resolved<Turbulence>>) -> bool {
    let Some(c) = choice else {
        return false;
    };
    field(ui, "Chosen by").on_hover_text(
        "FluidCraft picks the model from the Reynolds number and the inlet turbulence: laminar, the transition model, \
         or fully turbulent. A model you pick is locked.",
    );
    let mut reset = false;
    in_row(ui, |ui| {
        if c.is_auto() {
            ui.label("FluidCraft (automatic)").on_hover_text(c.explain("Turbulence"));
        } else {
            ui.label("you (locked)").on_hover_text(c.explain("Turbulence"));
            reset = ui.small_button("Make automatic").on_hover_text("Let FluidCraft pick the model from the flow regime again").clicked();
        }
    });
    ui.end_row();
    reset
}

/// The physics continuum a run uses: the first region's, else the first one.
fn run_physics(case: &Case) -> Option<&fluidcraft_case::setup::Continuum> {
    let s = &case.setup;
    s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics)).or(s.physics.get(0))
}

/// The glossary's plain words for a label, as a hover text.
fn explain(label: &str) -> String {
    fluidcraft_api::glossary::lookup(label).map(|t| t.plain.to_string()).unwrap_or_default()
}

/// The width from here to the edge of what is seen: a panel that scrolls sideways can have more.
pub(crate) fn room(ui: &egui::Ui) -> f32 {
    ui.available_width().min(ui.clip_rect().max.x - ui.cursor().min.x)
}

/// A note that wraps at the edge of what is seen, also below a row that is wider.
pub(crate) fn note(ui: &mut egui::Ui, text: impl Into<egui::WidgetText>) -> egui::Response {
    let text = text.into().into_galley(ui, Some(egui::TextWrapMode::Wrap), room(ui).max(60.0), egui::TextStyle::Body);
    ui.label(text)
}

/// Fields side by side, which go on below where a narrow panel ends.
pub(crate) fn in_row<R>(ui: &mut egui::Ui, add: impl FnOnce(&mut egui::Ui) -> R) -> egui::InnerResponse<R> {
    let room = room(ui).max(60.0);
    // from the top of its cell: a grid centres a row as if it had one line, and cut off the second
    ui.vertical(|ui| {
        ui.set_max_width(room);
        ui.horizontal_wrapped(add).inner
    })
}

/// The unit after a number in a row, which may have none. (An empty text in a row that goes on below
/// takes the next one back to the row's left, over the number.)
pub(crate) fn unit_after(ui: &mut egui::Ui, unit: &str) {
    if !unit.is_empty() {
        ui.weak(unit);
    }
}

/// Cards side by side, their tops in line, with more rows of them right below where the window ends:
/// `add` draws each after [`keep_together`] with its width.
pub(crate) fn cards<R>(ui: &mut egui::Ui, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    // the row starts low and grows with its cards: a layout in all the room there is starts as high
    // as the rest of the window, and its second row comes below that
    let row = egui::vec2(ui.available_width(), ui.spacing().interact_size.y);
    ui.allocate_ui_with_layout(row, egui::Layout::left_to_right(egui::Align::Min).with_main_wrap(true), |ui| {
        ui.spacing_mut().item_spacing = egui::vec2(10.0, 10.0);
        add(ui)
    })
    .inner
}

/// In a row that wraps, goes on below when the next `width` points do not fit on this line, so
/// that a word stays with the field after it.
pub(crate) fn keep_together(ui: &mut egui::Ui, width: f32) {
    let started = ui.cursor().min.x > ui.max_rect().min.x + 1.0;
    if started && ui.layout().main_wrap() && ui.available_size_before_wrap().x < width {
        ui.end_row();
        ui.set_row_height(ui.spacing().interact_size.y);
    }
}

/// What a property panel at its narrowest cuts off: what it draws past its edge, each with where
/// it ends, the texts cut short with "…", those written over each other, the units written twice, and
/// those of numbers that are shown in another. For the tests of the panels, which want none. A table
/// that scrolls sideways in a place of its own does not count, nor a text longer than the box it is
/// typed in.
#[cfg(test)]
pub(crate) fn past_the_edge(mut panel: impl FnMut(&mut egui::Ui)) -> Vec<String> {
    let mut v = drawn_past(276.0, |ui| egui::ScrollArea::both().show(ui, &mut panel).content_size.x);
    v.extend(other_units(&mut panel));
    v
}

/// The units a panel writes after its numbers that are not the ones it shows them in, when a person
/// prefers feet and pounds.
#[cfg(test)]
fn other_units(panel: &mut impl FnMut(&mut egui::Ui)) -> Vec<String> {
    use fluidcraft_case::units::{preferring, shown_in, Preferred};
    preferring(Preferred::preset("US").expect("a preset"), || {
        let (shapes, _) = drawn(276.0, |ui| egui::ScrollArea::both().show(ui, &mut *panel).content_size.x);
        let lines = lines(&shapes);
        // (the unit of a file, on the button that picks it, has no number before it in its row)
        let after_a_number = |at: &egui::Rect| {
            let before = lines.iter().filter(|(r, _)| (r.center().y - at.center().y).abs() < 4.0 && r.max.x <= at.min.x);
            before.max_by(|a, b| a.0.max.x.total_cmp(&b.0.max.x)).is_some_and(|(_, t)| t.replace(',', ".").parse::<f64>().is_ok())
        };
        let other = lines.iter().filter(|(r, t)| shown_in(t) != t && after_a_number(r));
        other.map(|(_, t)| format!("\"{t}\" is written after a number in {}", shown_in(t))).collect()
    })
}

/// [`past_the_edge`] for a page that fills a window `wide` points wide and does not scroll sideways.
#[cfg(test)]
pub(crate) fn past_the_window(wide: f32, mut page: impl FnMut(&mut egui::Ui)) -> Vec<String> {
    drawn_past(wide, |ui| {
        page(ui);
        ui.min_rect().width()
    })
}

/// Where `page` writes each of its texts in a window `wide` points wide.
#[cfg(test)]
pub(crate) fn texts_on(wide: f32, mut page: impl FnMut(&mut egui::Ui)) -> Vec<(String, egui::Pos2)> {
    let (shapes, _) = drawn(wide, |ui| {
        page(ui);
        wide
    });
    shapes
        .iter()
        .filter_map(|(_, s)| match s {
            egui::Shape::Text(t) => Some((t.galley.text().to_string(), t.pos)),
            _ => None,
        })
        .collect()
}

/// What `draw` draws past `edge`, when it says that it is wider than that.
#[cfg(test)]
fn drawn_past(edge: f32, draw: impl FnMut(&mut egui::Ui) -> f32) -> Vec<String> {
    let (shapes, wide) = drawn(edge, draw);
    let over = wide > edge + 1.0;
    let past = |x: f32| over && x > edge + 1.0;
    let mut v = vec![];
    if over {
        v.push(format!("it is {wide:.0} wide"));
    }
    v.extend(shapes.iter().filter_map(|(_, s)| match s {
        egui::Shape::Text(t) if t.galley.elided => Some(format!("cut short: {}", t.galley.text())),
        egui::Shape::Text(t) if past(t.pos.x + t.galley.rect.max.x) => Some(format!("{:.0}: {}", t.pos.x + t.galley.rect.max.x, t.galley.text())),
        egui::Shape::Rect(r) if past(r.rect.max.x) => Some(format!("{:.0}: a box that starts at {:.0}", r.rect.max.x, r.rect.min.x)),
        _ => None,
    }));
    v.extend(written_over(&shapes));
    v.extend(unit_twice(&shapes));
    v
}

/// Each line of the texts drawn, with where it is seen: a field shows as much of a long path as it has room for.
#[cfg(test)]
fn lines(shapes: &[(egui::Rect, egui::Shape)]) -> Vec<(egui::Rect, String)> {
    // (not the names of a plot's upright axes, which are turned)
    let texts = shapes.iter().filter_map(|(seen, s)| if let egui::Shape::Text(t) = s { Some((*seen, t)) } else { None }).filter(|(_, t)| t.angle == 0.0);
    // (in a row that goes on below, a text's lines start at the row's left, and its first at its place)
    let rows = texts.flat_map(|(seen, t)| t.galley.rows.iter().map(move |r| (r.rect_without_leading_space().translate(t.pos.to_vec2()).intersect(seen), r.text().trim().to_string())));
    rows.filter(|(_, text)| !text.is_empty()).collect()
}

/// The units that are written twice: "0.2 m" with an "m" of its own right after it.
#[cfg(test)]
fn unit_twice(shapes: &[(egui::Rect, egui::Shape)]) -> Vec<String> {
    let lines = lines(shapes);
    let after = |a: &egui::Rect, b: &egui::Rect| (a.center().y - b.center().y).abs() < 4.0 && (0.0..24.0).contains(&(b.min.x - a.max.x));
    // (two numbers side by side are no units)
    let is_unit = |word: &str| fluidcraft_case::units::parse_unit(word).is_ok() && !word.contains(|c: char| c.is_ascii_digit());
    let ends = lines.iter().filter_map(|(r, t)| Some((r, t, t.rsplit(' ').next()?))).filter(|(.., word)| is_unit(word));
    ends.filter(|(r, _, unit)| lines.iter().any(|(b, t)| t == unit && after(r, b))).map(|(_, t, unit)| format!("\"{t}\" has another \"{unit}\" after it")).collect()
}

/// The texts that are written over each other: a row whose last line lies behind the next row.
#[cfg(test)]
fn written_over(shapes: &[(egui::Rect, egui::Shape)]) -> Vec<String> {
    // (the boxes of two lines right below each other touch)
    let lines: Vec<(egui::Rect, String)> = lines(shapes).into_iter().map(|(r, t)| (r.shrink(2.0), t)).filter(|(r, _)| r.is_positive()).collect();
    let mut v = vec![];
    for (i, (a, one)) in lines.iter().enumerate() {
        v.extend(lines[i + 1..].iter().filter(|(b, _)| a.intersects(*b)).map(|(_, other)| format!("\"{one}\" and \"{other}\" are written over each other")));
    }
    v
}

/// The shapes `draw` draws in a high window `wide` points wide, each with the part of the window it is seen in, and
/// what `draw` returns.
#[cfg(test)]
fn drawn(wide: f32, mut draw: impl FnMut(&mut egui::Ui) -> f32) -> (Vec<(egui::Rect, egui::Shape)>, f32) {
    fn each(seen: egui::Rect, s: egui::Shape, all: &mut Vec<(egui::Rect, egui::Shape)>) {
        match s {
            egui::Shape::Vec(v) => v.into_iter().for_each(|s| each(seen, s, all)),
            s => all.push((seen, s)),
        }
    }
    let ctx = egui::Context::default();
    let mut last = (vec![], 0.0);
    // the first passes lay out, the last draws with the sizes they found
    for _ in 0..3 {
        let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(wide, 4000.0))), ..Default::default() };
        last = (vec![], 0.0);
        let out = ctx.run_ui(input, |ui| last.1 = draw(ui));
        out.shapes.iter().for_each(|s| each(s.clip_rect, s.shape.clone(), &mut last.0));
        out.drop_without_applying_deltas();
    }
    last
}

/// The label of a property. A long one takes two lines in a narrow panel: on one it left no room
/// for the value beside it.
pub(crate) fn field(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let widest = (0.36 * ui.clip_rect().width()).max(96.0);
    let label = egui::WidgetText::from(text).into_galley(ui, Some(egui::TextWrapMode::Wrap), widest, egui::TextStyle::Body);
    let r = ui.label(label);
    match fluidcraft_api::glossary::lookup(text) {
        // also what F1 explains over it, or in the field on its row
        Some(t) => crate::help::explained(r, t),
        None => r,
    }
}

/// Flat, resizable docks share a single separator with the scene.
fn dock(v: &egui::Visuals) -> egui::Frame {
    egui::Frame::new().fill(v.panel_fill).inner_margin(egui::Margin::symmetric(7, 5))
}

/// Draw `add` in the room that is left; what is wider than the panel grows it, but only as far as
/// `room` (the panel's largest width less its margins) and what is wider still is cut off. A
/// right-hand panel that grows to content past its own largest size has its right end where the
/// content ends, which is outside the window, and it is not seen at all: a line that cannot wrap
/// (a long file path, a long name) must not do that.
fn clipped<R>(ui: &mut egui::Ui, room: f32, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    let rect = ui.available_rect_before_wrap();
    let mut child = ui.new_child(egui::UiBuilder::new().max_rect(rect).layout(egui::Layout::top_down(egui::Align::Min)));
    let widest = egui::Rect::from_min_size(rect.min, egui::vec2(room.max(rect.width()), rect.height()));
    child.shrink_clip_rect(widest);
    let r = add(&mut child);
    let right = child.min_rect().max.x.min(widest.max.x).max(rect.max.x);
    ui.allocate_rect(egui::Rect::from_min_max(rect.min, egui::pos2(right, rect.max.y)), egui::Sense::hover());
    r
}

/// `text` with its first letter in upper case, for a sentence on its own (a hover text).
pub(crate) fn upper_first(text: &str) -> String {
    let mut c = text.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// A two-column property grid.
pub(crate) fn grid(ui: &mut egui::Ui, body: &mut dyn FnMut(&mut egui::Ui)) {
    // a width at all is what makes a note in the second column wrap at the edge of the panel
    let wide = ui.clip_rect().width();
    egui::Grid::new("props").num_columns(2).max_col_width(wide).striped(true).spacing([12.0, 6.0]).show(ui, |ui| body(ui));
}

/// A number for a property field: plain decimals for everyday sizes, scientific otherwise.
/// A field for a convergence window or its start, `v` counted in `unit`: seconds ("s"), or
/// whole iterations or time steps.
fn counted<'a>(v: &'a mut f64, min: f64, unit: &str) -> egui::DragValue<'a> {
    if unit == "s" {
        egui::DragValue::new(v).range(min..=1e9).speed(0.01).custom_formatter(|v, _| fmt_num(v)).suffix(" s")
    } else {
        egui::DragValue::new(v).range(min..=1e9).speed(1.0).max_decimals(0).suffix(format!(" {unit}"))
    }
}

pub(crate) fn fmt_num(v: f64) -> String {
    let a = v.abs();
    if v == 0.0 || (1e-3..1e5).contains(&a) {
        let s = format!("{v:.6}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        format!("{v:.4e}")
    }
}

/// A label of the status bar with the glossary entry of `term` as help on hover.
fn status_label(ui: &mut egui::Ui, text: String, term: &str) -> egui::Response {
    let r = ui.label(text);
    match fluidcraft_api::glossary::lookup(term) {
        Some(t) => r.on_hover_text(fluidcraft_api::glossary::tooltip(t)),
        None => r,
    }
}

/// Wall-clock time per iteration or time step: milliseconds below 0.1 s.
fn per_step(s: f64) -> String {
    if s < 0.1 {
        format!("{:.1} ms", s * 1e3)
    } else if s < 10.0 {
        format!("{s:.2} s")
    } else {
        format!("{s:.0} s")
    }
}

/// Memory in MB, or GB from 1 GB on.
fn memory(bytes: u64) -> String {
    if bytes < 1_000_000_000 {
        format!("{:.0} MB", bytes as f64 / 1e6)
    } else {
        format!("{:.1} GB", bytes as f64 / 1e9)
    }
}

fn fmt_time(s: f64) -> String {
    if s < 90.0 {
        format!("{s:.0} s")
    } else if s < 5400.0 {
        format!("{:.0} min", s / 60.0)
    } else {
        format!("{:.1} h", s / 3600.0)
    }
}

impl eframe::App for Studio {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        // automatic values follow the part, speed and fluid (not an undo point of their own)
        self.session.refresh_auto();
        // a field edit is made a command when the field is let go, labelled by what it changed
        self.edits.begin_frame(self.session.case.clone());
        self.commanded = false;
        let done = self.control.as_ref().map(|c| c.poll(&mut self.session)).unwrap_or_default();
        if !done.is_empty() {
            self.agent_did(done);
        }
        self.poll(&ctx);
        self.session.tick_autosave();
        for n in std::mem::take(&mut self.session.notices) {
            self.error(n);
        }
        self.shortcuts(&ctx);
        // drag and drop part or case files onto the window: what a drop does, while they are
        // held over it
        let tunnel = !crate::setuptree::is_setup_case(&self.session.case) || !self.session.case.tunnel.parts.is_empty();
        crate::dragdrop::show_files_hint(&ctx, self.running(), tunnel);
        let dropped: Vec<PathBuf> = ctx.input(|i| i.raw.dropped_files.iter().map(|f| f.path().to_path_buf()).filter(|p| !p.as_os_str().is_empty()).collect());
        for p in dropped {
            self.open_path(p);
        }

        let header = egui::Frame::new().fill(crate::theme::HEADER).inner_margin(egui::Margin::symmetric(10, 5));
        let state = egui::Panel::top("menu").frame(header).show(ui, |ui| self.menu(ui)).inner;
        if let Some(solution) = state {
            let band = egui::Frame::new().fill(ui.visuals().faint_bg_color).inner_margin(egui::Margin::symmetric(6, 4));
            egui::Panel::top("ribbon").frame(band).show(ui, |ui| self.ribbon(ui, solution));
        }
        // the windows open below the menu and the ribbon, not over them
        crate::modal::set_work_area_top(&ctx, ui.available_rect_before_wrap().top());
        if self.start_page {
            egui::CentralPanel::default().show(ui, |ui| self.start_page_ui(ui));
        } else {
            self.workbench(ui, &ctx);
            self.finish_activation(&ctx);
        }
        if let Some(c) = self.newcase.show(&ctx) {
            self.create_case(c);
        }
        if let Some(p) = self.import_settings.show(&ctx, &mut self.session) {
            match self.exec("case.import_settings", p) {
                Ok(r) => {
                    let n = r["imported"].as_u64().unwrap_or(0);
                    self.note(format!("Imported settings of {n} objects from the other case"));
                }
                Err(e) => self.error(e),
            }
        }
        self.save_prompt(&ctx);
        self.mesh_import_window(&ctx);
        self.airfoil_window(&ctx);
        if let Some((fields, history)) = crate::solution::clear_dialog(&ctx, &mut self.solution, self.session.run_number()) {
            self.clear_solution(fields, history);
        }
        self.ask_next(&ctx);
        self.watch_study(&ctx);
        for asked in self.wind_comfort.show(&ctx, &self.session) {
            match asked {
                crate::windcomfort::Asked::Wind(p, from) => self.ask(Pending::Wind(p, from)),
                crate::windcomfort::Asked::Run(id, p) => match self.exec(id, p) {
                    Ok(r) => {
                        self.after_agent();
                        self.notes(&r);
                        self.wind_comfort.done(id, &r);
                        // (whose data the buildings are)
                        if let Some(c) = r["credit"].as_str() {
                            self.info(c);
                        }
                        if let Some(p) = r["wrote"].as_str().filter(|_| id == "wind_comfort.report") {
                            self.info(format!("wrote {p}"));
                            open_in_browser(Path::new(p));
                        }
                    }
                    Err(e) => self.error(format!("wind comfort: {e}")),
                },
            }
        }
        let output = self.session.output_dir();
        let session = &self.session;
        for (err, line) in self.animation.show(&ctx, &session.case, &output, &|| session.saved_states()) {
            if err {
                self.error(line);
            } else {
                self.info(line);
            }
        }
        let views = &self.field_views;
        let run = || fluidcraft_api::blender::run_drawn(&self.session);
        for (ok, line) in self.blender.show(&ctx, &self.session.case, &output, &run, &|n: &str| views.camera(n)) {
            if ok {
                self.info(line);
            } else {
                self.error(line);
            }
        }
        self.settings_window(&ctx);
        let has_part = self.part.is_some();
        let node = self.palette.open.then(|| (if self.selection.len() > 1 { self.selection_word() } else { self.selected.label() }, self.node_menu()));
        let recent = if self.palette.open { self.recent.entries() } else { vec![] };
        if let Some(a) = self.palette.show(&ctx, &self.session.case, has_part, node.as_ref().map(|(l, m)| (l.as_str(), m.as_slice())), &recent) {
            self.palette_act(&ctx, a);
        }
        if let Some(a) = self.glossary.show(&ctx) {
            self.guide.open_at(a);
        }
        self.guide.show(&ctx, self.app_icon.id());
        if let Some(a) = self.notices.show(&ctx, &self.log) {
            self.notice_act(&ctx, a);
        }
        self.data_table_window(&ctx);
        show_about(&ctx, &mut self.about_open, self.app_icon.id());
        self.bug_report.check_for_crash();
        let log_lines: Vec<String> = if self.bug_report.open { self.log.iter().map(|(_, l)| l.clone()).collect() } else { vec![] };
        self.bug_report.show(&ctx, &log_lines);
        if self.prefs.check_updates && !self.update_check_started {
            self.update_check.start(&ctx, false);
        }
        self.update_check_started = true;
        self.update_check.poll(&self.prefs.skipped_update);
        if let Some(v) = self.update_check.show(&ctx) {
            self.prefs.skipped_update = v;
        }
        if self.field_functions.open {
            let catalog = fluidcraft_api::scenes::catalog(&self.session.case, self.field_views.fields.as_deref());
            for (id, p) in self.field_functions.show(&ctx, &self.session.case, &catalog) {
                self.field_function_command(&id, p);
            }
        }
        if let Some((id, p)) = self.import_parts.show(&ctx, &self.session.case) {
            self.exec_command(&id, p, true);
        }
        if let Some((id, p)) = self.setup_dialogs.show(&ctx, &self.session.case) {
            self.exec_command(&id, p, true);
        }
        let running = self.running();
        let asked = self.states.show(&ctx, &mut self.session, running);
        for (err, line) in asked.log {
            if err {
                self.error(line);
            } else {
                self.info(line);
            }
        }
        if let Some(f) = asked.opened {
            self.field_views.set_fields(f);
        }
        if asked.closed {
            self.show_own_fields();
        }
        if let Some(file) = asked.resume {
            self.resume(crate::solution::Kept::InFile(file), None);
        }
        if let Some((st, folder, own)) = asked.export {
            self.export.open_state(st, folder, own);
        }
        match self.report_window.show(&ctx, &self.session.case) {
            // through the command layer: kept with the case, undone like any change
            Some(crate::reportdialog::Asked::Scene(sc)) => self.exec_command("object.set", serde_json::json!({ "kind": Kind::Scene, "name": sc.name, "object": sc }), false),
            Some(crate::reportdialog::Asked::Plot(m)) => self.exec_command("object.set", serde_json::json!({ "kind": Kind::Monitor, "name": m.name, "object": *m }), false),
            Some(crate::reportdialog::Asked::Create(p)) => self.create_report(p),
            None => {}
        }
        if let Some(p) = self.export.show(&ctx, &self.session, self.field_views.fields.as_deref()) {
            // through the command layer, as an agent would (export.vtk)
            match self.exec("export.vtk", p) {
                Ok(r) => {
                    let what = r["source"].as_str().unwrap_or("the flow field");
                    self.info(format!("wrote {} ({what})", r["wrote"].as_str().unwrap_or("")));
                    for n in r["notes"].as_array().into_iter().flatten().filter_map(|n| n.as_str()) {
                        self.info(format!("export: {n}"));
                    }
                }
                Err(e) => self.error(format!("export flow field: {e}")),
            }
        }
        // "Try several values…" in a number's menu
        if let Some((node, field)) = ctx.data_mut(|d| d.remove_temp::<(String, String)>(crate::study::asked_id())) {
            match fluidcraft_api::study::key_of(&self.session.case, &node, &field) {
                Ok(key) => {
                    self.study.add_input(&mut self.session, &key);
                    self.open_tab(NodeId::Study);
                }
                Err(e) => self.note(format!("a study cannot vary this number: {e}")),
            }
        }
        // the units in force; a unit picked from a number's menu or the Units window
        fluidcraft_case::units::set_case_override(self.session.case.units.clone());
        for e in [crate::unitswindow::apply_asked(&ctx, &mut self.session, &mut self.units_window), self.units_window.show(&ctx, &mut self.session)].into_iter().flatten() {
            self.error(e);
        }
        let outs = [self.jobs.show(&ctx, &mut self.session), self.versions.show(&ctx, &mut self.session), self.compare.show(&ctx, &mut self.session), self.advisor.show(&ctx, &mut self.session, &self.mesh_status)];
        let running = self.running();
        if let Some(a) = self.history.show(&ctx, &self.session, running) {
            self.history_act(a);
        }
        for o in outs {
            for (err, line) in o.log {
                if err {
                    self.error(line);
                } else {
                    self.info(line);
                }
            }
            if o.case_changed {
                self.commanded = true;
                self.edits.rebase(&self.session.case);
                self.after_agent();
            }
        }
        if self.preflight {
            let issues = self.preflight_issues();
            let mesh = self.mesh_status.get(&self.session.case.solver.mesh);
            if let Some(a) = crate::preflight::summary(&ctx, &mut self.preflight, &self.session, mesh, &issues) {
                self.action(&ctx, a);
            }
        }
        if ctx.input(|i| crate::keys::pressed(i, crate::keys::Do::WhatIsThis)) {
            self.what_is_this(&ctx, true);
        }
        self.keys_window.show(&ctx);
        self.macro_frame(&ctx);
        if let Some((name, field, value)) = self.models_window.show(&ctx, &self.session.case) {
            let mut p = serde_json::json!({ "name": name });
            p[field] = value;
            self.exec_command("physics.set", p, false);
        }
        self.settle_edits(&ctx);
        self.observe_selection();
        self.sync_run(&ctx);
        let title = crate::recent::window_title(self.session.case_path.as_deref(), self.session.dirty());
        if title != self.title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.title = title;
        }
    }

    /// Keep the recent cases, the settings and how fast runs go here for the next session.
    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        self.recent.store(storage);
        self.recent_macros.store(storage);
        crate::unitswindow::store(storage);
        crate::preflight::store_speeds(storage);
        self.store_views(storage);
        self.prefs.store(storage);
    }
}

impl Studio {
    /// Use the same glossary entry in the full strip and the compact pop-up.
    fn field_description(&self, ui: &mut egui::Ui) {
        match self.strip_term.and_then(fluidcraft_api::glossary::lookup) {
            Some(t) => {
                ui.label(RichText::new(t.term).strong());
                // (a scroll area takes 64 points at least when it is not told otherwise: more than the
                // strip has left, so the title went out of it)
                egui::ScrollArea::vertical().id_salt("description_text").min_scrolled_height(0.0).show(ui, |ui| {
                    ui.label(RichText::new(fluidcraft_api::glossary::tooltip(t)).small());
                });
            }
            None => {
                ui.weak("Point at a property or click in a field to see its description.");
            }
        }
    }

    fn description_strip(&self, ui: &mut egui::Ui) {
        egui::Panel::bottom("description")
            .exact_size(STRIP_HEIGHT)
            .resizable(false)
            .frame(egui::Frame::new().inner_margin(egui::Margin { left: 0, right: 0, top: 6, bottom: 0 }))
            .show(ui, |ui| {
                self.field_description(ui);
            });
    }

    /// A node's default action asked for its first field: once one takes the keyboard it is done;
    /// when none does (the node has nothing to type in) the node explains itself.
    fn finish_activation(&mut self, ctx: &egui::Context) {
        let Some(w) = self.activating else { return };
        match crate::defaultact::check(w, ctx.cumulative_pass_nr(), crate::defaultact::pending(ctx)) {
            Some(timed_out) => {
                self.activating = None;
                if timed_out {
                    crate::defaultact::clear(ctx);
                    self.what_is_this(ctx, false);
                }
            }
            None => ctx.request_repaint(),
        }
    }

    /// The palette found a field behind "More settings": open the disclosure of its panel and go
    /// to a node that has the panel (the selected one when it does, else the first).
    fn show_more(&mut self, panel: &str) {
        self.show_browser();
        self.prefs.set_more(panel, true);
        let case = &self.session.case;
        let automated = |n: &NodeId| matches!(n, NodeId::Obj(Kind::Mesh, m) if case.meshes.by_name(m).is_some_and(|m| matches!(m.kind, fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { .. } })));
        if panel == crate::automesh::PANEL && !automated(&self.selected) {
            let first = case.meshes.iter().map(|m| NodeId::obj(Kind::Mesh, &m.name)).find(|n| automated(n));
            match first {
                Some(n) => {
                    self.selected = n;
                    self.reveal = true;
                }
                None => self.note("No automated mesh in this case yet: add one under Meshes > New"),
            }
        }
    }

    /// Draw the docks before the scene so edits can finish before a new selection is applied.
    fn workbench(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        let ctx = ctx.clone();
        // The status bar and picking also need a current selection in Focus.
        self.tidy_selection();
        crate::selection::set(&self.selection);
        if self.prefs.workspace == crate::prefs::Workspace::Focus {
            self.tree_filter.pass = Default::default();
        }
        self.open_output_on_errors();
        let bar = egui::Frame::new().fill(ui.visuals().panel_fill).inner_margin(egui::Margin::symmetric(10, 5));
        egui::Panel::bottom("status").frame(bar).show(ui, |ui| {
            self.run_track(ui);
            ui.horizontal(|ui| {
                self.output_switch(ui);
                self.macro_status(ui);
                self.status_bar(ui);
                self.selection_status(ui);
                self.status_note(ui);
                self.latest_line(ui);
            })
        });
        // the panels say again what their lists have the mouse over; the views come after them
        self.panel_hover = None;
        let mut cmds = vec![];
        let mut carried = None;
        let full = ui.available_width();
        if self.renaming.is_some() || self.activating.is_some() {
            self.show_browser();
        }
        let right = self.prefs.workspace.dock_right(full);
        if self.prefs.workspace != crate::prefs::Workspace::Focus {
            let widest = (full * 0.35).max(290.0);
            // room for the names of a new case's models, where the window has it
            let width = (full * 0.23).clamp(290.0, 330.0);
            egui::Panel::left("tree").resizable(true).default_size(width).min_size(215.0).max_size(widest).frame(dock(ui.visuals())).show(ui, |ui| {
                // Let the user resize the browser, not a long node name or a property row.
                clipped(ui, ui.available_width(), |ui| {
                    (cmds, carried) = self.tree_card(ui, &ctx, !right);
                    if !right {
                        self.inspector(ui, &ctx);
                    }
                });
            });
        }
        if right {
            let widest = (full * 0.4).max(310.0);
            egui::Panel::right("properties").resizable(true).default_size(310.0).min_size(220.0).max_size(widest).frame(dock(ui.visuals())).show(ui, |ui| {
                clipped(ui, widest - 14.0, |ui| self.inspector(ui, &ctx));
            });
        }
        // the tree's commands run once the properties are drawn: a value being typed there
        // is handed over when the click in the tree takes its focus, before the pick moves on
        if !cmds.is_empty() {
            ctx.request_repaint();
        }
        for c in cmds {
            self.command(&ctx, c);
        }
        match carried {
            Some(crate::dragdrop::Carried::Dropped(Ok(d))) => {
                self.exec_command(&d.command, d.params, true);
                self.note(format!("{}{}", d.words, crate::undo::hint(&self.session)));
            }
            Some(crate::dragdrop::Carried::Dropped(Err(why))) => self.note(why),
            _ => {}
        }
        if self.prefs.output_open {
            egui::Panel::bottom("output").resizable(true).default_size(130.0).frame(dock(ui.visuals())).show(ui, |ui| self.output(ui));
        }
        if !self.recovery.is_empty() {
            egui::Panel::top("recovery").frame(dock(ui.visuals())).show(ui, |ui| self.recovery_banner(ui));
        }
        egui::CentralPanel::default().frame(egui::Frame::new().fill(ui.visuals().panel_fill).inner_margin(4)).show(ui, |ui| self.work_area(ui));
    }

    fn show_browser(&mut self) {
        if self.prefs.workspace == crate::prefs::Workspace::Focus {
            self.prefs.workspace = crate::prefs::Workspace::Model;
        }
    }

    fn inspector(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        let compact = ui.available_height() < 335.0;
        if let Some(t) = crate::help::field_term(ctx).filter(|_| self.prefs.description) {
            self.strip_term = Some(t.term);
        }
        ui.horizontal(|ui| {
            ui.label(RichText::new("PROPERTIES").size(11.5).strong().weak());
            if self.prefs.description && compact {
                ui.menu_button("Description", |ui| {
                    ui.set_width(310.0);
                    ui.set_max_height(180.0);
                    self.field_description(ui);
                })
                .response
                .on_hover_text("Explain the last property you pointed at");
            }
        });
        if self.prefs.description && !compact {
            self.description_strip(ui);
        }
        self.properties_scroll(ui);
    }

    /// The simulation tree with the next step above it. Returns what its clicks and drops ask
    /// for, to be done once the properties are drawn.
    fn tree_card(&mut self, ui: &mut egui::Ui, ctx: &egui::Context, share: bool) -> (Vec<Command>, Option<crate::dragdrop::Carried>) {
        let panel = ui.max_rect();
        ui.horizontal(|ui| {
            ui.label(RichText::new("BROWSER").size(11.5).strong().weak());
            let path = self.session.case_path.as_deref();
            let file = path.and_then(|p| p.file_name()).map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "Untitled".into());
            ui.add(egui::Label::new(RichText::new(file).small()).truncate())
                .on_hover_text(path.map_or_else(|| "Not saved yet. Use File > Save case.".to_string(), |p| p.display().to_string()));
        });
        let mut cmds = vec![];
        let busy = self.running();
        let (issues, facts) = self.mesh_status.advice(&self.session);
        self.next_step(ui, &issues, &facts);
        let bar = self.tree_filter.bar(ui);
        crate::tree::set_pass_time(self.timing().map(|t| t.1));
        crate::tree::set_met(self.run.as_ref().map(|r| r.met.clone()).unwrap_or_default());
        crate::tree::set_values(self.answers.values.clone());
        crate::tree::set_runs(self.answers.runs, self.session.study.as_ref().map(|h| h.progress(|p| p.spec.name.clone())));
        // on a narrow window the tree has the properties under it
        let split = share.then(|| crate::setuptree::split_height(ui));
        let tree_h = split.map_or_else(|| ui.available_height(), |s| s.0);
        let mut badges = self.mesh_status.badges();
        if let Some((n, _, _)) = &self.mesh_job {
            badges.entry(n.clone()).or_default().making = true;
        }
        let stale: Vec<String> = badges.iter().filter(|(_, b)| b.stale.is_some()).map(|(n, _)| NodeId::obj(Kind::Mesh, n).path()).collect();
        crate::icons::set_marks(ctx, self.mark_cache.get(&self.session.case, self.session.history.entries().len(), stale));
        self.tree_filter.prepare(ctx, &self.session, &issues, self.part.is_some(), &self.selected, self.reveal);
        let area = egui::ScrollArea::both().id_salt("tree_scroll").max_height(tree_h).auto_shrink([false, false]).show(ui, |ui| {
            ui.spacing_mut().indent = 14.0;
            ui.spacing_mut().item_spacing.y = 1.0;
            ui.spacing_mut().interact_size.y = 19.0;
            let mut st = TreeState {
                selected: &self.selected,
                renaming: &mut self.renaming,
                focus_rename: self.focus_rename,
                has_part: self.part.is_some(),
                busy,
                reveal: self.reveal,
                issues: &issues,
                meshes: &badges,
                pass: Some(&mut self.tree_filter.pass),
            };
            cmds = tree(ui, &self.session.case, &mut st);
        });
        // a node carried over the tree: what a drop does, or why not; let go, it is done
        let carried = crate::dragdrop::finish(ctx, &self.session.case, crate::nodeactions::state(busy, self.part.is_some()));
        self.tree_filter.track(ctx, bar.union(area.inner_rect), panel);
        self.focus_rename = false;
        self.reveal = false;
        if let Some((h, total)) = split {
            crate::setuptree::divider(ui, h, total);
        }
        (cmds, carried)
    }

    fn properties_scroll(&mut self, ui: &mut egui::Ui) {
        // each node keeps its own scroll position, so a newly picked node shows from the top
        egui::ScrollArea::both().id_salt(("props_scroll", &self.selected)).auto_shrink([false, false]).show(ui, |ui| self.properties(ui));
    }

    /// A new error line opens the Output panel, so it is not missed while the panel is closed.
    fn open_output_on_errors(&mut self) {
        // each line gets its time stamp now, also while the panel is closed
        self.outlog.sync(&self.log);
        if self.log.len() > self.output_seen && self.log[self.output_seen..].iter().any(|(err, _)| *err) {
            self.prefs.output_open = true;
        }
        self.output_seen = self.log.len();
    }

    /// While the Output panel is closed, its latest line stands in the status bar.
    fn latest_line(&mut self, ui: &mut egui::Ui) {
        if self.prefs.output_open {
            return;
        }
        let Some((_, line)) = self.log.last() else { return };
        // it stands there already while it is the note of the moment
        if self.status_note.as_ref().is_some_and(|(note, _)| note == line) {
            return;
        }
        ui.separator();
        let text = RichText::new(line.lines().next().unwrap_or_default()).weak();
        let r = ui.add(egui::Label::new(text).truncate().sense(egui::Sense::click()));
        if r.on_hover_text(line.as_str()).on_hover_cursor(egui::CursorIcon::PointingHand).clicked() {
            self.prefs.output_open = true;
        }
    }

    /// Open or close the Output panel.
    fn output_switch(&mut self, ui: &mut egui::Ui) {
        let tip = "Every message of this session, with what it was about";
        if ui.selectable_label(self.prefs.output_open, "Output").on_hover_text(tip).clicked() {
            self.prefs.output_open = !self.prefs.output_open;
        }
        ui.separator();
    }

    /// The run as a track: how far it is, with a mark for each saved state.
    fn run_track(&mut self, ui: &mut egui::Ui) {
        let Some(r) = &self.run else { return };
        let step = if r.in_precursor { &r.pre_samples } else { &r.samples }.last().map_or(0, |s| s.step);
        let (id, total) = (self.session.run_number(), r.last_step());
        let asked = self.timebar.track(ui, &mut self.session, id, step, total);
        self.states_asked(asked);
    }

    /// Show the start page, without the error of an earlier visit.
    fn show_start_page(&mut self) {
        self.start_page = true;
        self.start_error = None;
    }

    /// The start page; what it asks for is done here.
    fn start_page_ui(&mut self, ui: &mut egui::Ui) {
        use crate::start::StartAct;
        let has_case = self.session.case_path.is_some() || self.session.dirty() || self.part.is_some();
        let act = crate::start::show(ui, self.app_icon.id(), &self.newcase.forms, &self.examples, &self.recent, &self.recovery, has_case, self.start_error.as_deref());
        if act.is_some() {
            self.start_error = None;
        }
        match act {
            Some(StartAct::New(Some(k))) => self.ask(Pending::NewCase(Some(k))),
            Some(StartAct::New(None)) => self.ask(Pending::Create(crate::newcase::Create::Empty)),
            Some(StartAct::Open) => self.ask(Pending::Open(None)),
            Some(StartAct::OpenRecent(p)) => self.ask(Pending::Open(Some(p))),
            Some(StartAct::OpenExample(k)) => match crate::examples::open_path(&self.examples[k]) {
                Ok(p) => self.ask(Pending::Open(Some(p))),
                Err(e) => self.start_error = Some(format!("The example could not be copied to {}: {e}", crate::examples::copy_dir(&self.examples[k]).display())),
            },
            Some(StartAct::Forget(p)) => self.recent.remove(&p),
            Some(StartAct::Pin(p, pin)) => self.recent.set_pinned(&p, pin),
            Some(StartAct::Restore(id)) => self.recover("recovery.open", id),
            Some(StartAct::Discard(id)) => self.recover("recovery.discard", id),
            Some(StartAct::Back) => self.start_page = false,
            Some(StartAct::Tutorial(k)) => self.guide.open_tutorial(k),
            Some(StartAct::Guide) => self.guide.open_at(""),
            None => {}
        }
    }

    /// Offer back work lost when FluidCraft stopped unexpectedly.
    fn recovery_banner(&mut self, ui: &mut egui::Ui) {
        use crate::recovery_banner::Act;
        match self.recovery_view.show(ui, &self.recovery) {
            Some(Act::Restore(id)) => self.recover("recovery.open", id),
            Some(Act::Discard(id)) => self.recover("recovery.discard", id),
            Some(Act::DiscardAll) => self.discard_all_recovered(),
            None => {}
        }
    }

    /// Throw away every entry of the banner. In one call rather than a `recovery.discard` each,
    /// which on Windows would look the running processes up once per entry.
    fn discard_all_recovered(&mut self) {
        let all = std::mem::take(&mut self.recovery);
        let ids: Vec<&str> = all.iter().map(|(id, _)| id.as_str()).collect();
        let dir = self.session.autosave.as_ref().map(|a| a.dir.clone()).unwrap_or_else(fluidcraft_api::recovery::recovery_dir);
        match fluidcraft_api::recovery::discard_all(&dir, &ids) {
            Ok(n) => self.info(format!("discarded the autosaved work of {n} sessions")),
            Err(e) => self.error(e),
        }
    }

    /// Restore (`recovery.open`) or throw away (`recovery.discard`) work lost in a crash.
    fn recover(&mut self, cmd: &str, id: String) {
        self.recovery.retain(|(i, _)| *i != id);
        match self.exec(cmd, serde_json::json!({ "id": id })) {
            Ok(_) if cmd == "recovery.open" => {
                self.info("restored the autosaved case; save it to keep it");
                self.reset_case_views();
                self.after_agent();
                self.selected = crate::setuptree::home(&self.session.case);
                self.start_page = false;
                self.show_kept_solution();
            }
            Ok(_) => self.info("discarded the autosaved work"),
            Err(e) => self.error(e),
        }
    }

    /// Where the case stands, above the tree: how the run goes or what it found, then the one
    /// thing to do next (the first red problem, else the first yellow one, with its fix; a Draft
    /// at Standard; "press Run" when all is green), the fidelity with its cost and the ladder.
    fn next_step(&mut self, ui: &mut egui::Ui, issues: &[fluidcraft::case::CaseIssue], facts: &fluidcraft_advisor::Facts) {
        use crate::answer::Stand;
        use fluidcraft::case::Severity;
        let first = issues.iter().find(|i| i.is_error()).or_else(|| issues.iter().find(|i| i.severity == Severity::Warning));
        let stand = self.stand(facts);
        let outdated = if self.running() || self.session.run.is_none() { None } else { self.session.solution_outdated() };
        let no_part = self.part.is_none() && self.session.missing_for_run().is_some();
        // a study goes on with its tab closed too; the case can start no run meanwhile, so nothing
        // here asks for one
        let study = crate::study::in_a_line(&self.session);
        let can_run = study.is_none();
        let failed = matches!(stand, Some(Stand::Failed(_))) && outdated.is_none();
        let run_fix = self.run.as_ref().and_then(|r| r.fix.as_ref()).map(|f| f.label.clone()).filter(|_| failed && can_run);
        // a Draft has done its part: the same case at Standard is the next step, one click away (also
        // in a case opened again that is as its last run was made)
        let done = stand == Some(Stand::Done) || matches!(stand, Some(Stand::Stored(_))) && facts.run.as_ref().is_some_and(|r| r.finished);
        let draft_done = done && outdated.is_none() && fluidcraft::preflight::level_of(&self.session.case) == Some(fluidcraft::preflight::Level::Draft);
        let finer = (draft_done && can_run).then_some(fluidcraft::preflight::Level::Standard);
        let mut fix = None;
        let mut import = false;
        let mut go_to = None;
        let mut open_scene = None;
        let mut level = None;
        let mut go_finer = false;
        let mut fix_run = false;
        let mut longer = None;
        let mut open_table = None;
        let mut open_study = false;
        let round_buildings = self.session.case.wind_comfort.is_some();
        let every_wind = round_buildings && self.wind_comfort.all_run(ui.ctx(), &self.session);
        let mut open_wind_comfort = false;
        let mut back = None;
        egui::Frame::group(ui.style()).show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.spacing_mut().item_spacing.y = 4.0;
            // one wind of a study: which, and the way back
            if let Some(w) = self.wind_shown() {
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("The wind from {}", w.from))
                        .on_hover_text("One direction of the study of the wind comfort, as a case of its own. The buildings are turned so that this wind blows along +X.");
                    if w.study.is_some() && ui.button("Back to the study").on_hover_text("Open the case the study belongs to, with its map").clicked() {
                        back = w.study.clone();
                    }
                });
            }
            if let Some(t) = study {
                let r = ui.add(egui::Label::new(RichText::new(t).color(crate::preflight::ok_text(ui))).sense(egui::Sense::click()));
                open_study = r.on_hover_cursor(egui::CursorIcon::PointingHand).on_hover_text("Click for the study: what has been run so far, and Stop").clicked();
            }
            // the run first: how it stands and what it found
            if let Some(stand) = &stand {
                let said = crate::answer::Said {
                    answer: self.answers.answer.as_ref(),
                    mesh: self.answers.mesh.as_ref(),
                    beside: self.answers.beside.as_ref(),
                    since: self.answers.since.as_ref().filter(|_| !self.running()),
                    outdated: outdated.as_deref(),
                    waits: !can_run,
                };
                open_table = crate::answer::show(ui, stand, said);
            }
            let ready = stand.is_none() && can_run;
            let says_next = no_part || first.is_some() || ready || run_fix.is_some();
            let next = |ui: &mut egui::Ui| {
                // (a finite-volume case on an imported mesh runs without a part)
                if no_part {
                    let t = if crate::setuptree::is_setup_case(&self.session.case) { "Next: import the part's STL file." } else { "Next: import the part to put in the wind tunnel." };
                    ui.colored_label(crate::preflight::error_text(ui), t);
                    import = ui.button("Import part…").clicked();
                } else if let Some(i) = first {
                    let c = if i.is_error() { crate::preflight::error_text(ui) } else { crate::preflight::warning_text(ui) };
                    // the headline only, the whole message on hover; a click goes to the node
                    // in plain words when the rule has them, the message with its numbers on hover
                    let said = crate::preflight::lead(i);
                    let head = headline(said);
                    let text = if head.len() < said.len() { format!("Next: {head} …") } else { format!("Next: {head}") };
                    let r = ui.add(egui::Label::new(RichText::new(text).color(c)).sense(egui::Sense::click()));
                    let whole = match crate::preflight::details(i) {
                        Some(d) => format!("{said}\n\nThe details: {d}"),
                        None => said.to_string(),
                    };
                    let r = r.on_hover_text(format!("{whole}\n\nClick to go to it in the tree.")).on_hover_cursor(egui::CursorIcon::PointingHand);
                    if r.clicked() {
                        go_to = crate::setuptree::node_of(&self.session.case, &i.node.0);
                    }
                    if let Some(f) = &i.fix {
                        if ui.button(&f.label).clicked() {
                            fix = Some((i.rule.clone(), i.node.0.clone()));
                        }
                    } else if crate::solution::RUN_LONGER.contains(&i.rule.as_str()) && matches!(stand, Some(Stand::Done | Stand::Stored(_))) && can_run {
                        let st = self.solution_state(None);
                        longer = crate::solution::longer_button(ui, &st).map(|n| (n, st.kept));
                    }
                } else if ready && round_buildings {
                    // (Run is the wind from one side alone; the button is the next in the row)
                    ui.colored_label(crate::preflight::ok_text(ui), if every_wind { "All directions run: see" } else { "Ready: run the directions in" });
                    open_wind_comfort = crate::windcomfort::button(ui);
                } else if ready {
                    ui.colored_label(crate::preflight::ok_text(ui), "Ready: press Run.");
                }
                if let Some(label) = &run_fix {
                    fix_run = ui.button(label).on_hover_text("Make this change and run again").clicked();
                }
            };
            if says_next {
                ui.horizontal_wrapped(next);
            }
            // how accurate the run will be and what that costs, where the eye is before Run (on an
            // imported mesh, whose cells are given, the cost alone)
            if !no_part && !self.running() && !first.is_some_and(|i| i.is_error()) {
                if let Some(l) = finer {
                    let cost = self.cost_of(l);
                    ui.horizontal_wrapped(|ui| {
                        go_finer = ui
                            .button(RichText::new(format!("Run at {}", l.label())).strong())
                            .on_hover_text("The Draft gave a rough answer on a coarse mesh. Standard makes the cells half the size, and its result is one to use.")
                            .clicked();
                        if let Some(c) = cost {
                            ui.label(RichText::new(c.line()).weak()).on_hover_text(c.tip());
                        }
                    });
                }
                // (what the finer level costs stands beside its button)
                let picker = if finer.is_some() { crate::preflight::level_picker } else { crate::preflight::level_and_cost };
                // (the cells of a mesh file that has not been read yet are not known)
                if fluidcraft::preflight::takes_level(&self.session.case) || self.run_cost().is_some() {
                    level = ui.horizontal_wrapped(|ui| picker(ui, &self.session, self.solver_mesh(), true)).inner;
                }
            }
            // the scenes the case has prepared (streamlines, vortices ...), one click away
            let prepared: Vec<String> = self.session.case.scenes.iter().filter(|s| s.kind != SceneKind::Geometry).map(|s| s.name.clone()).collect();
            // (while a run makes its mesh or sets its solver up they have nothing to show)
            let shown = self.run.as_ref().map_or(self.session.case_path.is_some(), |r| r.preparing().is_none());
            let scenes = !prepared.is_empty() && shown;
            // (unless the line that says what is next has it)
            let comfort = round_buildings && !(ready && first.is_none() && !no_part);
            if scenes || comfort {
                ui.horizontal_wrapped(|ui| {
                    if scenes {
                        ui.menu_button(format!("Scenes ({})", prepared.len()), |ui| {
                            for n in &prepared {
                                if ui.button(n).clicked() {
                                    open_scene = Some(n.clone());
                                    ui.close();
                                }
                            }
                        });
                    }
                    if comfort {
                        open_wind_comfort = crate::windcomfort::button(ui);
                    }
                });
            }
            let verdict = fluidcraft_advisor::verdict(issues, facts.run.as_ref(), &facts.study);
            // a run that goes is past "Ready to run", and is judged when it ends; so is a stored one of the case as
            // it is, whose checks were not kept when it was made (by an earlier version), and one whose study has run
            let ran = every_wind || matches!(stand, Some(Stand::Stored(_))) && self.answers.since.is_none() && facts.run.is_none();
            let past = (self.running() || !can_run || ran) && verdict.stage == fluidcraft_advisor::Stage::ReadyToRun;
            if !no_part && !past && crate::advisor::ladder(ui, &verdict) {
                self.advisor.open = true;
            }
        });
        let ctx = ui.ctx().clone();
        if let Some(p) = back {
            self.ask(Pending::WindStudy(p));
        }
        if let Some(n) = open_scene {
            self.open_tab(NodeId::obj(Kind::Scene, &n));
        }
        if open_wind_comfort || open_study && self.session.wind_comfort.as_ref().is_some_and(|h| h.running()) {
            self.wind_comfort.open = true;
        } else if open_study {
            self.open_tab(NodeId::Study);
        }
        if let Some(t) = open_table {
            let node = match t {
                crate::answer::Table::Values => NodeId::ReportValues,
                crate::answer::Table::Runs => NodeId::Runs,
            };
            self.command(&ctx, Command::Open(node));
        }
        if let Some(a) = level {
            self.action(&ctx, a);
        }
        if let Some(l) = finer.filter(|_| go_finer) {
            self.run_at(&ctx, l);
        }
        if fix_run {
            self.run_fix_and_again(&ctx);
        }
        if let Some((n, from)) = longer {
            self.run_longer(n, from);
        }
        if import {
            self.import_dialog();
        }
        if let Some((rule, node)) = fix {
            self.apply_fix(&rule, &node);
        }
        if let Some(n) = go_to {
            self.selected = n;
            self.reveal = true;
        }
    }

    /// Where the run stands, for the box above the tree: Studio's run, or in a case opened again
    /// its newest stored one, which its study can be making now; none before the case has run.
    fn stand(&self, facts: &fluidcraft_advisor::Facts) -> Option<crate::answer::Stand> {
        use crate::answer::Stand;
        let Some(run) = &self.run else {
            let stored = self.stored.get().filter(|_| self.session.run.is_none());
            return stored.map(|st| if self.session.study_makes(st) { Stand::Running } else { Stand::Stored(crate::stored::StoredRuns::label(st)) });
        };
        let Some((stopped, reason)) = &run.finished else {
            return Some(run.preparing().map_or(Stand::Running, Stand::NoValues));
        };
        let at = run.samples.last().map(|x| format!("{} {}", crate::solution::step_word(self.plotted_kind()), x.step));
        Some(match (stopped, at) {
            (_, None) if run.history_cleared => Stand::NoValues("The history of the run is cleared. Run goes on with its flow, and the plots start again.".into()),
            (true, _) if reason == "error" => {
                let error = self.session.run.as_ref().and_then(|r| r.progress(|p| p.error.clone()));
                Stand::Failed(crate::answer::cause(&error.unwrap_or_default()))
            }
            (true, at) => Stand::Stopped(at),
            // Initialize sets the solution up and waits
            (false, None) => Stand::NoValues("Initialised: the scenes show the start. Run and Step go on from it.".into()),
            // ended after the steps it was given (Step), not where its stopping criteria end it
            (false, at) if facts.run.as_ref().is_some_and(|r| r.stopped_early) => Stand::Stopped(at),
            (false, _) => Stand::Done,
        })
    }

    /// The frame ends: a settings field that changed the case and was let go becomes a command
    /// (`object.patch`, `case.set`), so it is journaled, undone as one step and replayable.
    fn settle_edits(&mut self, ctx: &egui::Context) {
        let r = self.edits.settle(ctx, &mut self.session, self.commanded);
        self.edit_settled(r);
    }

    fn edit_settled(&mut self, r: crate::edits::Settled) {
        use crate::edits::Settled;
        match r {
            Settled::Done { .. } => {
                self.commanded = true;
                self.after_agent();
            }
            Settled::Refused(why) => self.error(why),
            // a panel that changes the case without a command: said in debug builds, where it is fixed
            Settled::Unmapped if cfg!(debug_assertions) => self.error("internal: a panel changed the case without a command (see edits.rs); the change is not in the journal"),
            _ => {}
        }
    }
}

/// Whether command `id` can give the solver another mesh, which other things of the case follow: [`Studio::exec`] says what.
fn another_mesh(id: &str) -> bool {
    matches!(id, "solver.use_mesh" | "solver.set" | "object.delete" | "mesh.import" | "mesh.airfoil")
}

/// Ask for a mesh file: a Gmsh `.msh`, or any file inside an OpenFOAM `polyMesh` folder
/// (which selects the folder, since an OpenFOAM mesh is a folder of files).
fn pick_mesh_file() -> Option<PathBuf> {
    let p = rfd::FileDialog::new().add_filter("Gmsh mesh", &["msh"]).add_filter("OpenFOAM polyMesh (any file in the folder)", &["*"]).pick_file()?;
    if p.extension().is_some_and(|e| e.eq_ignore_ascii_case("msh")) {
        Some(p)
    } else {
        p.parent().map(Path::to_path_buf)
    }
}

/// Open a file with the system's default program (the browser for HTML).
pub fn open_in_browser(p: &std::path::Path) {
    #[cfg(target_os = "windows")]
    let r = fluidcraft::process::command("cmd").args(["/C", "start", ""]).arg(p).spawn();
    #[cfg(target_os = "macos")]
    let r = std::process::Command::new("open").arg(p).spawn();
    #[cfg(not(any(target_os = "windows", target_os = "macos")))]
    let r = std::process::Command::new("xdg-open").arg(p).spawn();
    let _ = r;
}

/// The boundary a tree node stands for, if it is drawn highlighted in a mesh scene: the wind
/// tunnel's region, or one of its boundaries (the sides of the tunnel and the part it covers).
/// The geometry scene highlights more, in every case ([`crate::pick::of_node`]).
fn mesh_highlight(n: &NodeId, case: &Case) -> Option<Highlight> {
    let tunnel = !crate::setuptree::is_setup_case(case);
    match n {
        NodeId::Setup(crate::setuptree::SetupNode::Region(r)) if tunnel && case.setup.regions.get(0).is_some_and(|x| &x.name == r) => Some(Highlight::Domain),
        NodeId::Setup(crate::setuptree::SetupNode::Boundary(r, b)) if tunnel => {
            crate::setuptree::boundary(&case.setup, r, b).and_then(|b| Highlight::of_surfaces(&b.surfaces))
        }
        _ => None,
    }
}

/// What a run counts its steps as: a steady one goes on in iterations, the others in time steps.
pub(crate) fn steps_word(steady: bool) -> &'static str {
    if steady {
        "iterations"
    } else {
        "steps"
    }
}

/// "Save fields every [10] [min wall-clock] keep [10]": the saved states a run writes, to open
/// later (File > Saved states…). A `steady` run is not asked about simulated time.
fn save_fields_row(ui: &mut egui::Ui, a: fluidcraft_case::results::SaveFieldsSettings, steady: bool) -> Option<fluidcraft_case::results::SaveFieldsSettings> {
    use fluidcraft_case::results::SaveUnit;
    let mut b = a;
    field(ui, "Save fields").on_hover_text(
        "Saved states: the run saves every zone and field now and then, so you can open any of those moments later, also while the run goes (File > Saved states…). The last state is always saved. (STAR-CCM+: Auto Save of simulation files every so many iterations or seconds; solution history)",
    );
    in_row(ui, |ui| {
        let mut on = b.enabled();
        if ui.checkbox(&mut on, "").on_hover_text("Save the fields while the run goes (off: only the last state)").changed() {
            b.every = if on { fluidcraft_case::results::SaveFieldsSettings::default().every } else { 0.0 };
            if on {
                b.unit = fluidcraft_case::results::SaveFieldsSettings::default().unit;
            }
        }
        ui.add_enabled_ui(on, |ui| {
            ui.label("every");
            let speed = if b.unit == SaveUnit::SimSeconds { 0.01 } else { 1.0 };
            ui.add(egui::DragValue::new(&mut b.every).range(0.0..=1e9).speed(speed));
            let word = |u: SaveUnit| if u == SaveUnit::Steps { steps_word(steady) } else { u.label() };
            egui::ComboBox::from_id_salt("save_fields_unit").selected_text(word(b.unit)).show_ui(ui, |ui| {
                for u in SaveUnit::ALL {
                    if !steady || u != SaveUnit::SimSeconds {
                        ui.selectable_value(&mut b.unit, u, word(u));
                    }
                }
            });
            keep_together(ui, 90.0);
            ui.label("keep");
            ui.add(egui::DragValue::new(&mut b.keep).range(0..=10000)).on_hover_text("The newest this many saved states of each run are kept; 0 keeps them all");
        });
    });
    ui.end_row();
    (b != a).then_some(b)
}

/// Restart files ("Autosave"): on or off, how often (minutes of wall-clock time) and how many to
/// keep. Returns the new settings when the user changed them.
fn autosave_row(ui: &mut egui::Ui, a: fluidcraft_case::restart::AutosaveSettings) -> Option<fluidcraft_case::restart::AutosaveSettings> {
    let mut b = a;
    field(ui, "Autosave").on_hover_text(
        "Restart files: the run saves its whole state now and then, so it can continue after a crash, a power cut or a restarted machine (Continue), or run for longer. (STAR-CCM+: Auto Save; Fluent: autosave data files)",
    );
    in_row(ui, |ui| {
        let mut on = b.enabled();
        if ui.checkbox(&mut on, "").on_hover_text("Save restart files while the run goes").changed() {
            b.every_minutes = if on { 15.0 } else { 0.0 };
            b.every_steps = 0;
        }
        ui.add_enabled_ui(on, |ui| {
            ui.label("every");
            ui.add(egui::DragValue::new(&mut b.every_minutes).range(1.0..=1440.0).speed(1.0).suffix(" min"));
            keep_together(ui, 90.0);
            ui.label("keep");
            ui.add(egui::DragValue::new(&mut b.keep).range(1..=20)).on_hover_text("The newest this many files are kept; older ones are deleted");
        });
    });
    ui.end_row();
    (b != a).then_some(b)
}

/// Where a finite-volume run goes, as a row of choices: Auto, the GPU or the CPU. `pick` gets
/// Some(None) for Auto and Some(Some(true)) for the GPU when one is clicked.
fn device_row(ui: &mut egui::Ui, set: Option<fluidcraft_case::numerics::RunDevice>, pick: &mut Option<Option<bool>>) {
    use fluidcraft_case::numerics::RunDevice;
    field(ui, "Device").on_hover_text("Auto: the GPU when the case runs on it and has enough cells, else the CPU. A case the GPU cannot take runs on the CPU, and the run says why before it starts. (STAR-CCM+: GPGPU usage; Fluent: Native GPU Solver)");
    in_row(ui, |ui| {
        let mut now = set;
        ui.selectable_value(&mut now, None, "Auto");
        ui.selectable_value(&mut now, Some(RunDevice::Gpu), "GPU");
        ui.selectable_value(&mut now, Some(RunDevice::Cpu), "CPU");
        if now != set {
            *pick = Some(now.map(|d| d == RunDevice::Gpu));
        }
    });
    ui.end_row();
}

/// The solver's precision as a row of choices: Automatic (with what it picks), single or mixed,
/// and double. A choice the solver cannot run yet says so on hover.
fn precision_row(ui: &mut egui::Ui, solver: &fluidcraft::case::SolverSpec, pick: &mut Option<Option<Precision>>) {
    let method = &solver.method;
    let auto_value = fluidcraft::preflight::auto_precision(method);
    let current = solver.precision.clone().unwrap_or_else(|| auto_value.clone());
    let auto = current.is_auto();
    field(ui, "Precision");
    in_row(ui, |ui| {
        let text = format!("Automatic: {}", auto_value.value.label(method));
        if ui.selectable_label(auto, text).on_hover_text(fluidcraft::preflight::explain_precision(&auto_value)).clicked() && !auto {
            *pick = Some(None);
        }
        for p in [Precision::Single, Precision::Double] {
            let mut r = ui.selectable_label(!auto && current.value == p, p.label(method));
            if !fluidcraft::preflight::precision_available(method, p) {
                let why = match (method, p) {
                    (fluidcraft::case::SolverMethod::Lbm { .. }, Precision::Double) => "This GPU has no 64-bit floats in its shaders: double runs on the CPU (set \"Run on\" to CPU)",
                    _ => "Comes in a later version; until then runs use the automatic precision",
                };
                r = r.on_hover_text(why);
            } else if matches!((method, p), (fluidcraft::case::SolverMethod::Lbm { .. }, Precision::Double)) {
                r = r.on_hover_text("64-bit populations: twice the memory, slower (about a quarter on the CPU, more on gaming GPUs with few 64-bit units), round-off far below the grid's error for long or tightly converged runs");
            } else if matches!((method, p), (fluidcraft::case::SolverMethod::FvRans { .. }, Precision::Single)) {
                r = r.on_hover_text("Mixed precision: the linear solves run in 32 bits while the residuals and the solution stay in 64 bits, so the answer is the double-precision one. About 1.2 to 1.4 times faster per iteration; it does not save memory");
            }
            if r.clicked() && (auto || current.value != p) {
                *pick = Some(Some(p));
            }
        }
    });
    ui.end_row();
}

/// The pressure solver as a row of choices: Automatic (with what it picks for this mesh), DIC and
/// AMG. Only the solvers with a pressure equation have one.
fn pressure_solver_row(ui: &mut egui::Ui, case: &fluidcraft::case::Case, pick: &mut Option<Option<fluidcraft::linear_solver::LinearSolver>>) {
    use fluidcraft::linear_solver::{self as ls, LinearSolver};
    if case.linear_solver_refused().is_some() {
        return;
    }
    let now = case.solver.linear_solver;
    let resolved = ls::resolved(case);
    field(ui, "Pressure solver").on_hover_text("The linear solver for the pressure equation. Automatic takes AMG on large meshes and DIC on small ones. (STAR-CCM+ and Fluent: Algebraic Multigrid, AMG)");
    in_row(ui, |ui| {
        let text = match resolved.value {
            LinearSolver::Auto => "Automatic".to_string(),
            v => format!("Automatic: {}", v.id().to_ascii_uppercase()),
        };
        if ui.selectable_label(now == LinearSolver::Auto, text).on_hover_text(ls::explain(case)).clicked() && now != LinearSolver::Auto {
            *pick = Some(None);
        }
        let tips = [
            (LinearSolver::Dic, "DIC", "Conjugate gradients with a diagonal incomplete Cholesky preconditioner: little setup, but the iterations grow with the mesh, so it is slow on meshes of a million cells or more"),
            (
                LinearSolver::Amg,
                "AMG",
                "Algebraic multigrid (STAR-CCM+ and Fluent: AMG): coarsens the mesh from its matrix and solves on the coarse levels, so the iterations stay about the same however fine the mesh. Costs a setup, so it pays on large meshes",
            ),
        ];
        for (c, name, tip) in tips {
            if ui.selectable_label(now == c, name).on_hover_text(tip).clicked() && now != c {
                *pick = Some(Some(c));
            }
        }
    });
    ui.end_row();
}

/// The multigrid's cycle, sweeps and the cell count the automatic solver takes AMG from, in a
/// collapsed group under the solver's values. Returns the field and the value to set, or `None`
/// to hand it back.
fn pressure_solver_advanced(ui: &mut egui::Ui, case: &fluidcraft::case::Case) -> Option<(&'static str, Option<serde_json::Value>)> {
    use fluidcraft::linear_solver::{AmgCycle, AmgOptions};
    if case.linear_solver_refused().is_some() {
        return None;
    }
    let o = case.solver.amg;
    let d = AmgOptions::default();
    let mut out = None;
    egui::CollapsingHeader::new("Multigrid (expert)").id_salt("amg_advanced").show(ui, |ui| {
        ui.weak("Settings of the algebraic multigrid (AMG). The defaults suit most cases; Reset hands one back.");
        grid(ui, &mut |ui| {
            field(ui, "AMG cycle").on_hover_text("How the solver visits the coarse levels: V once, W twice (stronger, the default), F in between. (STAR-CCM+ and Fluent: AMG cycle type)");
            in_row(ui, |ui| {
                let mut c = o.cycle;
                egui::ComboBox::from_id_salt("amg_cycle").selected_text(c.label()).show_ui(ui, |ui| {
                    for k in AmgCycle::ALL {
                        ui.selectable_value(&mut c, k, k.label());
                    }
                });
                if c != o.cycle {
                    out = Some(("amg_cycle", Some(serde_json::json!(c.label()))));
                }
                if o.cycle != d.cycle && ui.small_button("Reset").clicked() {
                    out = Some(("amg_cycle", None));
                }
            });
            ui.end_row();
            let counts = [
                ("amg_pre_sweeps", "Pre-sweeps", "Smoothing sweeps before the correction from the coarse level (at least 1). (Fluent: pre-sweeps)", o.pre_sweeps, d.pre_sweeps, 1usize, 10usize),
                ("amg_post_sweeps", "Post-sweeps", "Smoothing sweeps after it (at least 1). Unlike the pre-sweeps they make the solver non-symmetric, which it handles. (Fluent: post-sweeps)", o.post_sweeps, d.post_sweeps, 1, 10),
                ("amg_min_cells", "Automatic AMG from", "With the pressure solver on Automatic, meshes of at least this many cells use AMG, smaller ones DIC", o.auto_min_cells, d.auto_min_cells, 1, 100_000_000),
            ];
            for (f, label, tip, now, default, lo, hi) in counts {
                field(ui, label).on_hover_text(tip);
                in_row(ui, |ui| {
                    let mut n = now;
                    let r = ui.add(egui::DragValue::new(&mut n).range(lo..=hi).speed(if f == "amg_min_cells" { 1000.0 } else { 0.1 }));
                    if f == "amg_min_cells" {
                        ui.label("cells");
                    }
                    if r.changed() && n != now {
                        out = Some((f, Some(serde_json::json!(n))));
                    }
                    if now != default && ui.small_button("Reset").clicked() {
                        out = Some((f, None));
                    }
                });
                ui.end_row();
            }
        });
    });
    out
}

/// Help → About FluidCraft: version, licence, commercial licence, third-party licences and trademarks.
fn show_about(ctx: &egui::Context, open: &mut bool, app_icon: egui::TextureId) {
    crate::modal::window(ctx, "About FluidCraft").open(open).collapsible(false).resizable(false).default_width(440.0).show(ctx, |ui| {
        ui.horizontal(|ui| {
            ui.image((app_icon, egui::vec2(24.0, 24.0)));
            ui.heading(format!("FluidCraft Studio {}", env!("CARGO_PKG_VERSION")));
        });
        ui.label("Open-source CFD: lattice Boltzmann and finite-volume solvers, checked against published benchmarks.");
        ui.add_space(6.0);
        ui.label("Free software under the GNU Affero General Public License v3.0 or later (the file LICENSE). A commercial licence is available on request: contact@fluidcraft.io.");
        ui.label("Open-source components bundled with FluidCraft keep their own licences, listed in THIRD_PARTY_LICENSES.txt next to the program.");
        ui.horizontal(|ui| {
            ui.hyperlink_to("fluidcraft.io", "https://fluidcraft.io");
            ui.hyperlink_to("Source code", env!("CARGO_PKG_REPOSITORY"));
        });
        ui.add_space(6.0);
        ui.small(TRADEMARKS);
    });
}

/// The trademark notice shown in About and the README.
pub const TRADEMARKS: &str = "FluidCraft is not affiliated with, endorsed by or sponsored by Siemens, Ansys or OpenCFD. Simcenter STAR-CCM+ is a trademark of Siemens. Ansys Fluent is a trademark of Ansys, Inc. OpenFOAM is a trademark of OpenCFD Ltd. Other names are trademarks of their respective owners and are used only to describe compatibility and familiar terms.";

/// Tick boxes for the named surfaces a force or moment report is taken on: the whole part, or
/// any of the parts' surfaces `known`; names and patterns typed in are kept as they are, and
/// marked when they match none of the surfaces `valid` the solver gives loads on. `report` keeps
/// the text typed for one report apart from another's.
/// A number field of the reference rows; notes in `state` whether it is being edited (.0) and
/// whether it was let go (.1).
fn reference_number(ui: &mut egui::Ui, v: &mut f64, unit: &str, state: &mut (bool, bool)) {
    let speed = (v.abs() * 0.005).max(1e-6);
    let r = ui.add(egui::DragValue::new(v).range(1e-12..=1e12).speed(speed).custom_formatter(|v, _| fmt_num(v)).suffix(format!(" {unit}")));
    state.0 |= r.dragged() || r.has_focus();
    state.1 |= r.drag_stopped() || r.lost_focus();
}

/// A reference value that is automatic (None: `now`) unless set: its number in its unit, which
/// is yours once you type one, with "Auto" or "set by you" beside it (`explain` on hover, as
/// `value.explain` says); Reset hands it back, Keep this value makes the automatic one yours.
fn reference_optional(ui: &mut egui::Ui, id: (&str, &str), v: &mut Option<f64>, now: Option<f64>, (unit, dim): (&str, fluidcraft_case::units::Dim), explain: &str, state: &mut (bool, bool)) {
    use crate::quantity::{Num, Range, Typed};
    in_row(ui, |ui| {
        let auto = v.is_none();
        let shown = v.or(now.filter(|x| x.is_finite()));
        let o = Num::new(egui::Id::unique(("reference value", id.0, id.1)), shown, unit, dim).width(80.0).range(Range::above(0.0)).hint("import a part").source(auto).show(ui);
        state.0 |= o.editing;
        let asked = match o.typed {
            Some(Typed::Value(x)) => {
                *v = Some(x);
                state.1 = true;
                None
            }
            Some(t @ (Typed::Reset | Typed::Keep)) => Some(t),
            _ => None,
        };
        match crate::quantity::source(ui, auto, explain).or(asked) {
            Some(Typed::Reset) => {
                *v = None;
                state.1 = true;
            }
            Some(Typed::Keep) => {
                if let Some(x) = now.filter(|x| x.is_finite() && *x > 0.0) {
                    *v = Some(x);
                    state.1 = true;
                }
            }
            _ => {}
        }
    });
}

/// The reference values of a coefficient report, as rows of its properties grid, on the copy
/// `kind`: the area (the part's frontal area along X, a 2D section's chord × thickness, a value, or
/// a Frontal area report's), the length (moment coefficients), the speed and the density, each
/// automatic unless set. `used`: the values the case takes now and where each comes from, and
/// whether its body is a 2D section; `areas`: the Frontal area reports.
fn reference_rows(
    ui: &mut egui::Ui,
    report: &str,
    kind: &mut ReportKind,
    used: (Option<&ReferenceValues>, bool),
    areas: &[String],
    explain: &dyn Fn(&str) -> String,
    state: &mut (bool, bool),
) {
    use fluidcraft_case::units::Dim;
    let (used, section) = used;
    let (area, length, speed, density) = match kind {
        ReportKind::ForceCoefficient { reference_area, reference_speed, reference_density, .. } => (reference_area, None, reference_speed, reference_density),
        ReportKind::MomentCoefficient { reference_area, reference_length, reference_speed, reference_density, .. } => (reference_area, Some(reference_length), reference_speed, reference_density),
        _ => return,
    };
    let automatic = if section { "Chord × thickness" } else { "Frontal area along X" };
    field(ui, "Reference area").on_hover_text(if section {
        "A in ½ ρ U² A: the section's chord × the mesh's thickness unless you set one, so the coefficient is the section's for any thickness (STAR-CCM+ and Fluent: reference area)"
    } else {
        "A in ½ ρ U² A: the part's frontal area along X, the same for every solver, unless you set one or take a Frontal area report's (STAR-CCM+ and Fluent: reference area)"
    });
    ui.vertical(|ui| {
        match used {
            Some(u) if u.area.is_finite() => ui.label(format!("{} ({})", crate::quantity::told(u.area, "m²"), u.area_from)),
            Some(u) => ui.label(RichText::new(format!("no value ({})", u.area_from)).color(crate::preflight::warning_text(ui))),
            None => ui.weak(format!("({}; import a part to see it)", area.describe())),
        };
        in_row(ui, |ui| {
            let label = |a: &RefArea| match a {
                RefArea::Auto => automatic.to_string(),
                RefArea::Value(_) => "Set value".to_string(),
                RefArea::Report { report } => format!("From report \"{report}\""),
            };
            let mut pick = None;
            egui::ComboBox::from_id_salt("reference area").selected_text(label(area)).show_ui(ui, |ui| {
                if ui.selectable_label(area.is_auto(), automatic).clicked() {
                    pick = Some(RefArea::Auto);
                }
                if ui.selectable_label(matches!(area, RefArea::Value(_)), "Set value").clicked() && !matches!(area, RefArea::Value(_)) {
                    pick = Some(RefArea::Value(used.map(|u| u.area).filter(|a| a.is_finite() && *a > 0.0).unwrap_or(1.0)));
                }
                for n in areas {
                    let on = matches!(area, RefArea::Report { report } if report == n);
                    if ui.selectable_label(on, format!("From report \"{n}\"")).on_hover_text("Its value: the projected area of the part or of its surfaces").clicked() {
                        pick = Some(RefArea::Report { report: n.clone() });
                    }
                }
                if areas.is_empty() {
                    ui.weak("Add a Frontal area report to take the area from it");
                }
            });
            if let Some(p) = pick.filter(|p| p != area) {
                *area = p;
                state.1 = true;
            }
            if let RefArea::Value(v) = area {
                reference_number(ui, v, "m²", state);
            }
            // automatic or yours: Reset and Keep as for any value
            let now = used.map(|u| u.area).filter(|a| a.is_finite() && *a > 0.0);
            match crate::quantity::source(ui, area.is_auto(), &explain("reference_area")) {
                Some(crate::quantity::Typed::Reset) => {
                    *area = RefArea::Auto;
                    state.1 = true;
                }
                Some(crate::quantity::Typed::Keep) => {
                    if let Some(a) = now {
                        *area = RefArea::Value(a);
                        state.1 = true;
                    }
                }
                _ => {}
            }
        });
    });
    ui.end_row();
    if let Some(l) = length {
        let what = if section { "the section's chord" } else { "the part's larger extent along Y or Z" };
        field(ui, "Reference length").on_hover_text(format!("L in ½ ρ U² A L: {what} unless you set one (STAR-CCM+ and Fluent: reference length)"));
        reference_optional(ui, (report, "length"), l, used.and_then(|u| u.length), ("m", Dim::LENGTH), &explain("reference_length"), state);
        ui.end_row();
    }
    field(ui, "Reference speed").on_hover_text("U in ½ ρ U²: the inlet's speed unless you set one (STAR-CCM+: reference velocity; Fluent: reference values, velocity)");
    reference_optional(ui, (report, "speed"), speed, used.map(|u| u.speed), ("m/s", Dim::VELOCITY), &explain("reference_speed"), state);
    ui.end_row();
    field(ui, "Reference density").on_hover_text("ρ in ½ ρ U²: the fluid's density unless you set one (STAR-CCM+: reference density; Fluent: reference values, density)");
    reference_optional(ui, (report, "density"), density, used.map(|u| u.density), ("kg/m³", Dim::DENSITY), &explain("reference_density"), state);
    ui.end_row();
}

/// The unit the values of `of` are shown in (a report's display unit, a colour bar's unit): their own,
/// `si`, a unit of the same kind picked from a list, or one typed in (checked when it is let go:
/// "kN m" is taken, "m/s" is refused on a force, and so is a unit FluidCraft does not know).
/// `temperature`: whether the values are temperatures, which can be shown in °C, and not differences
/// of them.
pub(crate) fn display_unit_row(ui: &mut egui::Ui, of: &str, unit: &mut Option<String>, (si, temperature): (&str, bool), state: &mut (bool, bool)) {
    use fluidcraft::case::in_unit;
    // with no unit of their own they are shown in the preferred unit of their kind (Settings > Units)
    let preferred = Some(fluidcraft_case::units::shown_in(si)).filter(|u| in_unit(si, temperature, u).is_ok()).unwrap_or(si);
    let si_label = if si.is_empty() {
        "none (a plain number)".to_string()
    } else if preferred != si {
        format!("{preferred} (preferred)")
    } else if fluidcraft_case::units::parse_unit(si).is_ok_and(|(size, _)| size == 1.0) {
        format!("{si} (SI)")
    } else {
        // (a field in % or g/m³ is held in that)
        si.to_string()
    };
    let id = egui::Id::unique(("other display unit", of));
    let (mut text, mut problem) = ui.data_mut(|d| d.get_temp::<(String, String)>(id)).unwrap_or_default();
    let mut pick: Option<Option<String>> = None;
    ui.vertical(|ui| {
        in_row(ui, |ui| {
            let now = unit.as_deref().map(str::trim).filter(|u| !u.is_empty());
            egui::ComboBox::from_id_salt(("display unit", of)).selected_text(now.map_or(si_label.clone(), str::to_string)).show_ui(ui, |ui| {
                if ui.selectable_label(now.is_none(), &si_label).clicked() {
                    pick = Some(None);
                }
                for u in fluidcraft::case::display_units(si).into_iter().filter(|u| *u != si && in_unit(si, temperature, u).is_ok()) {
                    if ui.selectable_label(now == Some(u), u).clicked() {
                        pick = Some(Some(u.to_string()));
                    }
                }
            });
            keep_together(ui, 84.0);
            let r = ui
                .add(egui::TextEdit::singleline(&mut text).hint_text("other unit").desired_width(84.0))
                .on_hover_text("Type a unit of the same kind, such as kN m or km/h, then Enter");
            if r.changed() {
                problem.clear();
            }
            if r.lost_focus() && !text.trim().is_empty() {
                match in_unit(si, temperature, text.trim()) {
                    Ok(_) => {
                        pick = Some(Some(text.trim().to_string()));
                        text.clear();
                    }
                    Err(e) => problem = e,
                }
            }
        });
        if !problem.is_empty() {
            ui.colored_label(crate::preflight::warning_text(ui), &problem);
        }
    });
    ui.data_mut(|d| d.insert_temp(id, (text, problem)));
    if let Some(p) = pick.filter(|p| p != unit) {
        *unit = p;
        state.1 = true;
    }
}

/// `kind` with the reference values of `draft` (or a frontal area's direction): what the
/// report's panel changed on its copy.
fn with_draft(kind: &ReportKind, draft: &ReportKind) -> ReportKind {
    match (kind.clone(), draft) {
        (ReportKind::ForceCoefficient { direction, .. }, ReportKind::ForceCoefficient { reference_area, reference_speed, reference_density, .. }) => {
            ReportKind::ForceCoefficient { direction, reference_area: reference_area.clone(), reference_speed: *reference_speed, reference_density: *reference_density }
        }
        (ReportKind::MomentCoefficient { axis, about, .. }, ReportKind::MomentCoefficient { reference_area, reference_length, reference_speed, reference_density, .. }) => {
            ReportKind::MomentCoefficient { axis, about, reference_area: reference_area.clone(), reference_length: *reference_length, reference_speed: *reference_speed, reference_density: *reference_density }
        }
        (ReportKind::FrontalArea { .. }, ReportKind::FrontalArea { normal }) => ReportKind::FrontalArea { normal: *normal },
        (ReportKind::Surface { .. }, d @ ReportKind::Surface { .. })
        | (ReportKind::PressureDrop { .. }, d @ ReportKind::PressureDrop { .. })
        | (ReportKind::Statistic { .. }, d @ ReportKind::Statistic { .. })
        | (ReportKind::Volume { .. }, d @ ReportKind::Volume { .. })
        | (ReportKind::System { .. }, d @ ReportKind::System { .. })
        | (ReportKind::CentreOfPressure { .. }, d @ ReportKind::CentreOfPressure { .. })
        | (ReportKind::Probe { .. }, d @ ReportKind::Probe { .. }) => d.clone(),
        (k, _) => k,
    }
}

/// The first clause of a long message, for the one-line "Next:" box: up to its first ": ", ". "
/// or "; " when that says enough, else its first words. A short message stays whole.
fn headline(msg: &str) -> String {
    const LONG: usize = 110;
    if msg.chars().count() <= LONG {
        return msg.to_string();
    }
    let cut = [": ", ". ", "; "].iter().filter_map(|p| msg.find(p)).filter(|&i| i >= 25 && msg[..i].chars().count() <= LONG).min();
    match cut {
        Some(i) => msg[..i].to_string(),
        None => {
            let words: String = msg.chars().take(LONG).collect();
            words.rsplit_once(' ').map_or(words.clone(), |(a, _)| a.to_string())
        }
    }
}

/// What it means that a report "starts at the next sample", is "being worked out from the run's
/// solution", "takes effect when the run restarts or resumes" or "gets a value from the next run", on
/// hover.
fn pending_hint(p: &str) -> &'static str {
    use fluidcraft_api::report_table::{ANOTHER_RUN, FROM_SOLUTION, NEXT_RUN};
    match p {
        ANOTHER_RUN => "Added or changed after the run, which has not kept what it takes: a run of an earlier version of FluidCraft kept nothing of what was on the faces of a boundary, and a lattice Boltzmann run has only the forces it was asked for",
        NEXT_RUN => "The running solver cannot take this report as it goes (a force on named surfaces in a lattice Boltzmann run that started without any): it gets values in the next run (Solution > Start over), or when a run resumes from a restart file",
        FROM_SOLUTION => "Added or changed after the run: it gets its value from the flow the run ended with, in a moment",
        _ => "Added or changed since the run started: the run samples it from its next sample on, and its curves in the plots start there",
    }
}

const WINDOW_HINT: &str = "The window: all samples so far, the last N samples, the last T seconds (iterations on a steady run), or the samples from a step or a time on (STAR-CCM+: sample collection policy; Fluent: Average Over N iterations or time steps)";

/// A window of samples: its kind picked from a list, then its number (samples, s or a step);
/// with `off`, a first choice for none. A pick is set at once, a number when it is let go.
/// Windows from a step or a time start where the run is (`now`: its last step and time).
fn window_row(ui: &mut egui::Ui, w: &mut Option<fluidcraft::reports::Window>, off: Option<&str>, now: Option<(usize, f64)>, id: &str, state: &mut (bool, bool)) {
    use fluidcraft::reports::Window as W;
    let label = |w: &Option<W>| match w {
        None => off.unwrap_or("Off"),
        Some(W::All) => "All samples",
        Some(W::LastSamples(_)) => "Last samples",
        Some(W::LastTime(_)) => "Last seconds",
        Some(W::SinceStep(_)) => "Since step",
        Some(W::SinceTime(_)) => "Since time",
    };
    let (step, time) = now.unwrap_or((0, 0.0));
    let mut choices = vec![Some(W::All), Some(W::LastSamples(100)), Some(W::LastTime(1.0)), Some(W::SinceStep(step)), Some(W::SinceTime(time))];
    if off.is_some() {
        choices.insert(0, None);
    }
    in_row(ui, |ui| {
        let mut pick = None;
        egui::ComboBox::from_id_salt(id).selected_text(label(w)).show_ui(ui, |ui| {
            for c in choices {
                if ui.selectable_label(label(&c) == label(w), label(&c)).clicked() && label(&c) != label(w) {
                    pick = Some(c);
                }
            }
        });
        if let Some(p) = pick {
            *w = p;
            state.1 = true;
        }
        let r = match w {
            Some(W::LastSamples(n)) => Some(ui.add(egui::DragValue::new(n).range(1..=10_000_000).suffix(" samples"))),
            Some(W::SinceStep(n)) => Some(ui.add(egui::DragValue::new(n).range(0..=1_000_000_000))),
            Some(W::LastTime(t) | W::SinceTime(t)) => {
                let speed = (t.abs() * 0.005).max(1e-6);
                Some(ui.add(egui::DragValue::new(t).range(0.0..=1e12).speed(speed).custom_formatter(|v, _| fmt_num(v)).suffix(" s")))
            }
            _ => None,
        };
        if let Some(r) = r {
            state.0 |= r.dragged() || r.has_focus();
            state.1 |= r.drag_stopped() || r.lost_focus();
        }
    });
}

/// Ticks for the boundaries and derived parts of `choices` a surface statistic is taken on;
/// names in `parts` that are not among them show with a cross to take them out. With `auto`,
/// a first tick for none (what an empty list stands for, "the inlets"). True when it changed.
fn parts_picker(ui: &mut egui::Ui, parts: &mut Vec<String>, choices: &[String], auto: Option<&str>, id: &str) -> bool {
    let before = parts.clone();
    ui.vertical(|ui| {
        if let Some(a) = auto {
            let mut none = parts.is_empty();
            if ui.add_enabled(!none, egui::Checkbox::new(&mut none, a)).changed() && none {
                parts.clear();
            }
        }
        if choices.is_empty() {
            ui.weak("the case's boundaries and derived parts show here");
        }
        egui::ScrollArea::vertical().id_salt(id).max_height(180.0).show(ui, |ui| {
            for c in choices {
                let mut on = parts.contains(c);
                if ui.checkbox(&mut on, c.as_str()).changed() {
                    if on {
                        parts.push(c.clone());
                    } else {
                        parts.retain(|x| x != c);
                    }
                }
            }
        });
        for p in parts.clone().into_iter().filter(|p| !choices.contains(p)) {
            in_row(ui, |ui| {
                ui.label(&p).on_hover_text("A mesh surface or pattern, a boundary of a mesh that is not in use, or a name the case no longer has");
                if ui.small_button("x").on_hover_text("take it out").clicked() {
                    parts.retain(|x| *x != p);
                }
            });
        }
    });
    *parts != before
}

/// The surfaces a report is taken on, as tick boxes; returns the surfaces the mouse is over, for
/// the 3D views to highlight.
fn surfaces_picker(ui: &mut egui::Ui, surfaces: &mut Vec<String>, known: &[String], valid: &[String], report: &str) -> Option<Vec<String>> {
    let mut hovered = None;
    ui.vertical(|ui| {
        // ticked while no surface is: ticking it again takes them all out
        let mut whole = surfaces.is_empty();
        let r = ui.add_enabled(!whole, egui::Checkbox::new(&mut whole, "the whole part"));
        if r.hovered() {
            hovered = Some(vec!["*".to_string()]);
        }
        if r.changed() && whole {
            surfaces.clear();
        }
        if known.is_empty() {
            ui.weak("the part's named surfaces show here once it is imported");
        }
        egui::ScrollArea::vertical().id_salt("report surfaces").max_height(180.0).show(ui, |ui| {
            for s in known {
                let mut on = surfaces.contains(s);
                let r = ui.checkbox(&mut on, s.as_str());
                if r.hovered() {
                    hovered = Some(vec![s.clone()]);
                }
                if r.changed() {
                    if on {
                        surfaces.push(s.clone());
                    } else {
                        surfaces.retain(|x| x != s);
                    }
                }
            }
        });
        // patterns, and names no part has
        let typed: Vec<String> = surfaces.iter().filter(|s| !known.contains(s)).cloned().collect();
        for s in typed {
            in_row(ui, |ui| {
                let matched = valid.iter().filter(|k| fluidcraft::case::surface_matches(&s, k)).count();
                let r = if matched == 0 {
                    ui.label(RichText::new(&s).color(crate::preflight::error_text(ui))).on_hover_text("No surface of the case has this name")
                } else if s.contains('*') {
                    let r = ui.label(&s);
                    ui.weak(format!("matches {matched}"));
                    r
                } else {
                    ui.label(&s)
                };
                if r.hovered() {
                    hovered = Some(vec![s.clone()]);
                }
                if ui.small_button("x").on_hover_text("take it out").clicked() {
                    surfaces.retain(|x| *x != s);
                }
            });
        }
        let id = ui.make_persistent_id(("report surface pattern", report));
        let mut text: String = ui.data_mut(|d| d.get_temp(id)).unwrap_or_default();
        in_row(ui, |ui| {
            let edit = ui.add(egui::TextEdit::singleline(&mut text).hint_text("Part/* or a name").desired_width(140.0));
            let add = ui.small_button("Add").clicked() || (edit.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)));
            if add && !text.trim().is_empty() {
                let s = text.trim().to_string();
                if !surfaces.contains(&s) {
                    surfaces.push(s);
                }
                text.clear();
            }
        });
        ui.data_mut(|d| d.insert_temp(id, text));
    });
    hovered
}

/// What the user asked of a plot tab.
#[derive(Clone, Copy, Debug, PartialEq)]
enum PlotAct {
    SavePicture,
    ExportData,
    CopyData,
    Table,
    Lock,
    Unlock,
    Log(bool),
    /// A sliding window of this many steps; None: the whole run.
    Window(Option<usize>),
}

#[cfg(test)]
mod headline_tests {
    use super::headline;

    #[test]
    fn a_long_next_message_shows_its_first_clause() {
        let m = "32 cells across the body cannot resolve Reynolds number 6.7·10^4: the lattice switches Smagorinsky LES on to stay stable, so forces are indicative only";
        assert_eq!(headline(m), "32 cells across the body cannot resolve Reynolds number 6.7·10^4");
        assert_eq!(headline("Ready: press Run."), "Ready: press Run.");
        let no_stop = "word ".repeat(40);
        assert!(headline(&no_stop).chars().count() <= 110);
    }
}

#[cfg(test)]
mod run_tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn an_agent_that_only_looks_around_leaves_the_start_page() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        assert!(studio.start_page);
        let did = |command: &str, error: Option<&str>| vec![fluidcraft_api::control::Done { command: command.into(), error: error.map(String::from), touched: None, node: None }];
        for (command, error) in [("case.get", None), ("run.status", None), ("template.list", None), ("parts.add", Some("no such file"))] {
            studio.agent_did(did(command, error));
            assert!(studio.start_page, "{command}");
        }
        studio.agent_did(did("parts.add", None));
        assert!(!studio.start_page, "you see what the agent makes");
    }

    /// Every card of the New case window makes a case that a first run is done with in minutes.
    #[test]
    fn a_new_case_starts_at_draft_whatever_it_is_made_for() {
        use fluidcraft::preflight::{level_of, Level};
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        let dir = std::env::temp_dir().join(format!("fluidcraft-new-draft-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let ball = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&ball, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
        let ids: Vec<String> = studio.newcase.forms.iter().map(|f| f.id.clone()).collect();
        assert!(ids.len() >= 4, "{ids:?}");
        for id in ids {
            studio.create_case(crate::newcase::Create::Template(json!({"template": id, "part": ball})));
            assert_eq!((level_of(&studio.session.case), studio.part.is_some()), (Some(Level::Draft), true), "{id}");
            // (the wind tunnel has the file itself, the others a part of the case made from it)
            let said = if studio.session.case.tunnel.parts.is_empty() { "loaded " } else { "made the case's part (80 triangles)" };
            assert!(studio.log.iter().any(|(_, l)| l.starts_with(said)), "{id}: {:?}", studio.log);
        }
        studio.create_case(crate::newcase::Create::Empty);
        assert_eq!((level_of(&studio.session.case), studio.session.dirty()), (Some(Level::Draft), false));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The 3D view has a part that is placed in a frame where the frame puts it, also when the frame is moved.
    #[test]
    fn a_part_in_a_frame_is_shown_where_the_frame_puts_it() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        // (the frame's x axis is the y axis of the case)
        let site = |x: f64| json!({"frame": {"name": "Site", "origin": [x, 0, 0], "x": [0, 1, 0], "z": [0, 0, 1]}});
        let block = json!({"name": "Block", "source": {"type": "box", "size": [1, 1, 1]}, "placement": {"translate": [3, 0, 0], "frame": "Site"}});
        for (command, params, x) in [("frame.add", site(5.0), None), ("parts.add", block, Some(5.0)), ("frame.set", site(7.0), Some(7.0))] {
            studio.exec(command, params).unwrap_or_else(|e| panic!("{command}: {e}"));
            studio.after_agent();
            assert_eq!(studio.part_box, x.map(|x| ([x - 0.5, 2.5, -0.5], [x + 0.5, 3.5, 0.5])), "after {command}");
        }
    }

    /// Studio's fields change the case itself. What a run that has ended takes of it reaches the
    /// run once the mouse is let go, and the values come back to the plots and the tree.
    #[test]
    fn a_report_made_after_a_run_gets_its_value_and_follows_its_plane() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-reports-after-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let ctx = egui::Context::default();
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(ctx.clone()), None);
        studio.start_page = false;
        for (command, params) in [
            ("geometry.import", json!({"path": stl, "unit": "m"})),
            ("case.set", json!({"speed": 1.0, "out": dir.join("out")})),
            ("mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})),
            ("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})),
            ("solver.use_mesh", json!({"mesh": "Block"})),
            ("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})),
            ("object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}})),
        ] {
            studio.exec(command, params).unwrap_or_else(|e| panic!("{command}: {e}"));
        }
        studio.start(&ctx);
        let wait = |studio: &mut Studio, what: &str, there: &dyn Fn(&Studio) -> bool| {
            let from = std::time::Instant::now();
            while !there(studio) {
                assert!(from.elapsed().as_secs() < 120, "{what} did not come");
                std::thread::sleep(std::time::Duration::from_millis(20));
                studio.poll(&ctx);
            }
        };
        wait(&mut studio, "the end of the run", &|s| s.run.as_ref().is_some_and(|r| r.finished.is_some()));

        let c = &mut studio.session.case;
        let plane = |x: f64| serde_json::from_value(json!({"name": "Across", "shape": {"type": "plane", "origin": [x, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}})).unwrap();
        c.derived_parts.add(plane(1.0));
        // of a field that differs from plane to plane whatever the flow does
        let report: Report = serde_json::from_value(
            json!({"name": "Mean distance", "type": "surface", "statistic": "area_average", "field": "Distance from Z axis", "field_unit": "m", "parts": ["Across"]}),
        )
        .unwrap();
        let key = report.solver_key().unwrap();
        c.reports.add(report);
        // its values in the plots, a sample each
        let values = |s: &Studio| s.run.as_ref().unwrap().samples.iter().map(|x| x.surface_stat(key)).collect::<Vec<_>>();
        studio.sync_run(&ctx);
        wait(&mut studio, "the value", &|s| values(s).last().is_some_and(|v| v.is_finite()));
        let first = values(&studio);
        assert!(first.len() == 5 && first[..4].iter().all(|v| v.is_nan()), "{first:?}");
        wait(&mut studio, "the value in the tree", &|s| {
            s.answers.values.get("Mean distance").is_some_and(|v| v.text.ends_with(" m") && v.tip.contains("Made or changed after the run"))
        });

        // the plane is dragged: sent when the mouse is let go, not at every place on the way
        let given = |s: &Studio| s.session.run.as_ref().unwrap().progress(|p| p.reports_given);
        let before = given(&studio);
        let drag = |studio: &mut Studio, x: f64, pressed: bool| {
            studio.session.case.derived_parts.0[0] = plane(x);
            let pos = egui::pos2(5.0, 5.0);
            let events = vec![egui::Event::PointerMoved(pos), egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() }];
            ctx.run_ui(egui::RawInput { events, ..Default::default() }, |_| studio.sync_run(&ctx)).drop_without_applying_deltas();
        };
        drag(&mut studio, 1.5, true);
        assert_eq!(given(&studio), before);
        drag(&mut studio, 2.0, false);
        assert_eq!(given(&studio), before + 1);
        wait(&mut studio, "the value on the moved plane", &|s| values(s).last().is_some_and(|v| v.is_finite() && *v != first[4]));
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[cfg(test)]
mod row_tests {
    use super::*;

    type Draw<'a> = &'a dyn Fn(&mut egui::Ui);

    /// The coefficients of a 2D section do not divide by its frontal area, and the panel says so.
    #[test]
    fn the_drag_of_a_section_says_that_it_divides_by_the_chord() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        studio.exec("mesh.airfoil", serde_json::json!({"naca": "0012", "points_around": 40, "radius_chords": 10})).unwrap();
        let texts: Vec<String> = texts_on(330.0, |ui| studio.report_props(ui, "Drag coefficient")).into_iter().map(|t| t.0).collect();
        assert!(["0.01 m² (chord × thickness)", "Chord × thickness"].iter().all(|x| texts.iter().any(|t| t == x)), "{texts:?}");
        assert!(!texts.iter().any(|t| t.to_lowercase().contains("frontal area")), "{texts:?}");
    }

    /// What turned with the flow is told once, whichever way the flow was turned: an angle typed in the inlet's panel, or
    /// the fix of a problem.
    #[test]
    fn what_followed_a_change_is_told_once() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        studio.exec("mesh.airfoil", serde_json::json!({"naca": "0012", "points_around": 40, "radius_chords": 10})).unwrap();
        let told = |studio: &Studio| studio.log.iter().filter(|(_, l)| l == "\"Drag force\" and \"Drag coefficient\" are along the flow now").count();
        let before = told(&studio);
        studio.exec_command("case.set", serde_json::json!({"angle_of_attack": 4.0}), false);
        assert_eq!(told(&studio), before + 1, "{:?}", studio.log);
        let (region, name) = studio.session.case.tunnel_inlet().map(|(r, b)| (r.to_string(), b.to_string())).unwrap();
        let (up, along) = 6f64.to_radians().sin_cos();
        let out_of_the_plane = serde_json::json!({"region": region, "name": name, "kind": {"type": "inlet", "speed": 30.0, "direction": [along, 0.0, up]}});
        studio.exec("boundary.set", out_of_the_plane).unwrap();
        studio.apply_fix("boundary.inflow_off_plane", &format!("regions/{region}/{name}"));
        assert_eq!((told(&studio), studio.session.case.angle_of_attack()), (before + 2, Some(6.0)), "{:?}", studio.log);
    }

    /// The panel of a force offers the surfaces of the mesh in use: the part's, or an imported
    /// mesh's walls.
    #[test]
    fn a_force_is_taken_on_the_walls_of_the_mesh_in_use() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        let offered = |studio: &mut Studio| {
            let texts = texts_on(330.0, |ui| studio.report_props(ui, "Drag coefficient")).into_iter().map(|t| t.0);
            texts.filter(|t| ["Part/surface", "wall_airfoil", "inlet"].contains(&t.as_str())).collect::<Vec<_>>()
        };
        assert_eq!(offered(&mut studio), ["Part/surface"]);
        studio.exec("mesh.airfoil", serde_json::json!({"naca": "0012", "points_around": 40, "radius_chords": 10})).unwrap();
        assert_eq!(offered(&mut studio), ["wall_airfoil"]);
    }

    /// A case on an imported mesh is complete without a part: nothing asks for one, and the box above
    /// the tree says what the run costs.
    #[test]
    fn a_case_on_an_imported_mesh_asks_for_no_part_and_says_what_its_run_costs() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        let says = |studio: &mut Studio| {
            let ctx = egui::Context::default();
            for _ in 0..500 {
                studio.mesh_status.update(&studio.session.case, None, &ctx);
                if studio.solver_mesh().is_some() {
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            let mut v = texts_on(330.0, |ui| drop(studio.tree_card(ui, &ctx, false)));
            v.extend(texts_on(600.0, |ui| studio.view(ui, &NodeId::obj(Kind::Scene, "Geometry"))));
            v.into_iter().map(|t| t.0).collect::<Vec<_>>().join("\n")
        };
        let empty = says(&mut studio);
        assert!(["Next: import the part", "(none: press Import part", "Press Import part"].iter().all(|x| empty.contains(x)), "{empty}");
        // (a section that no other test makes: they run side by side, and share the files)
        studio.exec("mesh.airfoil", serde_json::json!({"naca": "0012", "points_around": 44, "radius_chords": 10})).unwrap();
        studio.mesh_status.refresh();
        let wing = says(&mut studio);
        assert!(["Ready: press Run.", " cells, ", " on the "].iter().all(|x| wing.contains(x)), "{wing}");
        assert!(
            ["(none needed: the case runs on the mesh \"NACA 0012\")", "No part is needed: the case runs on the mesh \"NACA 0012\"."].iter().all(|x| wing.contains(x)),
            "{wing}"
        );
        assert!(!wing.contains("mport part") && !wing.contains("mport the part"), "{wing}");
    }

    /// A mesh for which this computer has far too little memory: the box above the tree says so, and calls the case ready no
    /// more. A mesh that fits is as before.
    #[test]
    fn a_run_too_large_for_the_memory_is_not_called_ready() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        // (the cells are counted on a thread of its own: until then the box tells of the mesh before)
        let says = |studio: &mut Studio, cells: [usize; 3], count: &str| {
            let mesh = serde_json::json!({"name": "Block", "type": "polyhedral", "source": "block", "cells": cells});
            studio.exec("object.set", serde_json::json!({"kind": "mesh", "name": "Block", "object": mesh})).unwrap();
            let ctx = egui::Context::default();
            let mut said = String::new();
            for _ in 0..500 {
                studio.mesh_status.update(&studio.session.case, None, &ctx);
                said = texts_on(330.0, |ui| drop(studio.tree_card(ui, &ctx, false))).into_iter().map(|t| t.0).collect::<Vec<_>>().join("\n");
                if said.contains(count) {
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            said
        };
        for (id, p) in [
            ("parts.add", serde_json::json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})),
            ("mesh.add", serde_json::json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})),
            ("solver.set", serde_json::json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})),
            ("solver.use_mesh", serde_json::json!({"mesh": "Block"})),
        ] {
            studio.exec(id, p).unwrap();
        }
        let small = says(&mut studio, [40, 20, 20], "16.0 k cells");
        assert!(small.contains("16.0 k cells") && !small.contains("memory"), "{small}");
        let large = says(&mut studio, [2_000, 1_000, 1_000], "2000.00 M cells");
        assert!(large.contains("Next: too little memory to run 2000.00 M cells") && !large.contains("press Run"), "{large}");
    }

    /// While a study runs the case can start no run of its own: the box and the status bar say how
    /// far the study has come, and nothing asks for a run.
    #[test]
    fn while_a_study_runs_nothing_asks_for_a_run() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-study-goes-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        studio.exec("parts.add", serde_json::json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
        studio.exec("case.save", serde_json::json!({"path": dir.join("ball.fluidcraft.toml")})).unwrap();
        let says = |studio: &mut Studio| {
            let ctx = egui::Context::default();
            let mut v = texts_on(330.0, |ui| drop(studio.tree_card(ui, &ctx, false)));
            v.extend(texts_on(600.0, |ui| studio.status_bar(ui)));
            v.into_iter().map(|t| t.0).collect::<Vec<_>>()
        };
        let count = |v: &[String], t: &str| v.iter().filter(|x| x.contains(t)).count();
        let before = says(&mut studio);
        assert_eq!((count(&before, "Ready: press Run."), count(&before, "Ready to run"), count(&before, "Study: ")), (1, 1, 0), "{before:?}");
        studio.exec("study.start", serde_json::json!({"parameters": [{"key": "speed", "values": [10, 20]}]})).unwrap();
        let goes = says(&mut studio);
        studio.exec("study.stop", serde_json::json!({})).unwrap();
        assert_eq!((count(&goes, "press Run"), count(&goes, "Ready to run")), (0, 0), "{goes:?}");
        // (the status bar says it too, unless it has a mesh to tell of)
        assert!(count(&goes, "Study: run 1 of 2") >= 1 && !goes.iter().any(|t| t == "ready"), "{goes:?}");
        let after = says(&mut studio);
        assert_eq!((count(&after, "Ready: press Run."), count(&after, "Study: ")), (1, 0), "{after:?}");

        // nor while the wind comfort round a house is studied, which says so when it is over
        for (id, p) in [
            ("case.new", serde_json::json!({})),
            ("parts.add", serde_json::json!({"name": "House", "source": {"type": "box", "size": [8.0, 8.0, 6.0]}, "placement": {"translate": [0.0, 0.0, 3.0]}})),
            ("boundary.wind", serde_json::json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.1, "ground": 0.0}})),
            ("case.set", serde_json::json!({"cells": 8, "speed": 8.0})),
            ("wind_comfort.set", serde_json::json!({"directions": 4})),
            ("case.save", serde_json::json!({"path": dir.join("house.fluidcraft.toml")})),
            ("wind_comfort.start", serde_json::json!({})),
        ] {
            studio.exec(id, p).unwrap_or_else(|e| panic!("{id}: {e}"));
        }
        studio.watch_study(&egui::Context::default());
        let goes = says(&mut studio);
        studio.exec("wind_comfort.stop", serde_json::json!({})).unwrap();
        assert_eq!((count(&goes, "press Run"), count(&goes, "Ready to run")), (0, 0), "{goes:?}");
        assert!(count(&goes, "Wind comfort: direction 1 of 4") >= 1 && !goes.iter().any(|t| t == "ready"), "{goes:?}");
        while studio.exec("wind_comfort.status", serde_json::json!({"wait_s": 5})).unwrap()["state"] == "running" {}
        studio.watch_study(&egui::Context::default());
        assert!(studio.log.iter().any(|(_, l)| l.starts_with("Wind comfort: stopped after")), "{:?}", studio.log);
        assert!(studio.notices.list().is_empty(), "stopped by hand: {:?}", studio.notices.list());
        let after = says(&mut studio);
        assert_eq!((count(&goes, "Wind comfort…"), count(&after, "Wind comfort…"), count(&after, "Wind comfort: direction")), (1, 1, 0), "{after:?}");
        // in a tunnel with room for the house the study is what the case is for: Run is the wind from one side alone
        assert_eq!((count(&after, "Make the tunnel ready for the buildings"), count(&after, "press Run")), (1, 0), "{after:?}");
        studio.exec("wind_comfort.prepare", serde_json::json!({"level": "draft"})).unwrap();
        let ready = says(&mut studio);
        assert_eq!((count(&ready, "Ready: run the directions in"), count(&ready, "Wind comfort…"), count(&ready, "press Run")), (1, 1, 0), "{ready:?}");
        // and once they have been run it is there to be read
        studio.wind_comfort = crate::windcomfort::all_run(&studio.session, studio.session.output_dir(), |_| (0.5, 0.0));
        let run = says(&mut studio);
        assert_eq!((count(&run, "All directions run: see"), count(&run, "Wind comfort…"), count(&run, "Ready")), (1, 1, 0), "{run:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// One wind of a study opens on the picture of it where people walk, says which wind it is, and leads back to the
    /// study with its map.
    #[test]
    fn one_wind_of_a_study_leads_back_to_it() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-one-wind-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        let study = dir.join("house.fluidcraft.toml");
        for (id, p) in [
            ("parts.add", serde_json::json!({"name": "House", "source": {"type": "box", "size": [8.0, 8.0, 6.0]}, "placement": {"translate": [0.0, 0.0, 3.0]}})),
            ("wind_comfort.prepare", serde_json::json!({"level": "draft"})),
            ("wind_comfort.set", serde_json::json!({"directions": 4})),
            ("case.save", serde_json::json!({"path": study})),
        ] {
            studio.exec(id, p).unwrap_or_else(|e| panic!("{id}: {e}"));
        }
        // the case of one direction, as the study writes it
        let plan = fluidcraft_api::wind_comfort::Known::of(&studio.session.case, studio.session.output_dir().as_path()).unwrap().plan.clone();
        let (one, mut case) = (dir.join("from_180.fluidcraft.toml"), plan.case(180.0));
        case.scenes.0.insert(0, plan.scene(180.0));
        case.save(&one).unwrap();
        let says = |studio: &mut Studio| {
            let ctx = egui::Context::default();
            texts_on(330.0, |ui| drop(studio.tree_card(ui, &ctx, false)))
                .into_iter()
                .map(|t| t.0)
                .filter(|t| t.contains("wind from") || t.contains("the study"))
                .collect::<Vec<_>>()
        };
        let open = |studio: &Studio| (studio.session.case_path.clone().unwrap(), studio.wind_comfort.open);
        studio.wind_comfort.open = true;
        assert!(says(&mut studio).is_empty());
        // one that is gone leaves everything as it was
        studio.ask(Pending::Wind(dir.join("gone.fluidcraft.toml"), "90\u{b0} (E)".into()));
        assert_eq!((open(&studio), says(&mut studio).len()), ((study.clone(), true), 0));
        studio.ask(Pending::Wind(one.clone(), "180\u{b0} (S)".into()));
        assert_eq!(open(&studio), (one.clone(), false));
        assert_eq!(studio.tabs[studio.active], NodeId::obj(Kind::Scene, "Wind where people walk"));
        assert_eq!(says(&mut studio), ["The wind from 180\u{b0} (S)", "Back to the study"]);
        assert!(studio.recent.entries().iter().all(|e| e.path != one), "a direction is not among the recent cases");
        studio.ask(Pending::WindStudy(study.clone()));
        assert_eq!((open(&studio), says(&mut studio).len()), ((study, true), 0));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A study that ended by itself comes up in the corner with what it found, in the place of the notice of the run
    /// before it, and leads to its table.
    #[test]
    fn a_study_that_ends_has_a_notice_with_its_answer() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-study-ends-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let ctx = egui::Context::default();
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(ctx.clone()), None);
        for (id, p) in [
            ("parts.add", serde_json::json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})),
            ("mesh.add", serde_json::json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})),
            ("solver.use_mesh", serde_json::json!({"mesh": "Block"})),
            ("physics.set", serde_json::json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})),
            ("object.set", serde_json::json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}})),
            ("case.save", serde_json::json!({"path": dir.join("ball.fluidcraft.toml")})),
        ] {
            studio.exec(id, p).unwrap_or_else(|e| panic!("{id}: {e}"));
        }
        studio.notices.run_ended(&ctx, false, "the run before");
        studio.exec("study.start", serde_json::json!({"parameters": [{"key": "speed", "values": [1, 2]}], "name": "Two speeds"})).unwrap();
        // (as a frame finds it: it goes, then it has ended)
        let id = studio.session.study.as_ref().unwrap().id();
        studio.study_ran = Some(id);
        while studio.exec("study.status", serde_json::json!({"wait_s": 5})).unwrap()["state"] == "running" {}
        studio.notices.study_began();
        studio.watch_study(&ctx);
        let list = studio.notices.list();
        assert!(list.len() == 1 && list[0].title == "Two speeds finished" && !list[0].failed, "{list:?}");
        assert!(list[0].detail.starts_with("2 runs. Drag coefficient. Lowest ") && list[0].detail.contains("Inlet speed 1 m/s"), "{list:?}");
        studio.watch_study(&ctx);
        assert_eq!(studio.notices.list().len(), 1, "told once");
        let source = studio.notices.list()[0].source.clone();
        studio.notice_act(&ctx, crate::notice::Act::Results(source));
        assert!(studio.tabs.contains(&NodeId::Study));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A case opened again stands where its last run left it: a Draft has given a rough answer, and
    /// Standard is one click away. A run whose checks were not kept is not one still to be made.
    #[test]
    fn a_case_opened_again_goes_on_from_its_last_run() {
        use fluidcraft_case::results::{Column, RunManifest, RunWriter};
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-opened-again-{}", std::process::id()));
        let path = dir.join("ball.fluidcraft.toml");
        std::fs::create_dir_all(&dir).unwrap();
        let new_studio = || Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        let mut studio = new_studio();
        studio.exec("parts.add", serde_json::json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
        studio.exec("case.level", serde_json::json!({"level": "draft"})).unwrap();
        studio.exec("case.save", serde_json::json!({ "path": path })).unwrap();
        let column = |(name, unit): (&str, &str)| Column { name: name.into(), unit: unit.into() };
        let mut manifest = RunManifest::new(0, "fv_rans");
        manifest.case_file = Some(path.clone());
        manifest.columns = [("Fx", "N"), ("Fy", "N"), ("Fz", "N"), ("Cd", "-")].map(column).to_vec();
        let mut run = RunWriter::create(&studio.session.output_dir(), manifest, &studio.session.case.to_toml().unwrap()).unwrap();
        for i in 1..=50 {
            run.sample(i, i as f64, &[1.0, 0.0, 0.0, 0.5]).unwrap();
        }
        run.finish("finished", None).unwrap();

        let says = || {
            let (mut studio, ctx) = (new_studio(), egui::Context::default());
            studio.exec("case.open", serde_json::json!({ "path": path })).unwrap();
            studio.stored.poll(&studio.session, &ctx);
            studio.answers.update(&studio.session, studio.stored.get(), &ctx);
            texts_on(330.0, |ui| drop(studio.tree_card(ui, &ctx, false))).into_iter().map(|t| t.0).collect::<Vec<_>>()
        };
        let has = |v: &[String], t: &str| v.iter().any(|x| x.contains(t));
        let unchecked = says();
        assert!(has(&unchecked, "Run 1, finished") && has(&unchecked, "0.5"), "{unchecked:?}");
        assert!(!has(&unchecked, "Ready to run") && !has(&unchecked, "press Run") && !has(&unchecked, "Run at Standard"), "{unchecked:?}");
        let checks = fluidcraft_advisor::RunFacts { finished: true, steady: true, draft: true, steps: 50, ..Default::default() };
        std::fs::write(run.dir.join("checks.json"), serde_json::to_string(&checks).unwrap()).unwrap();
        let checked = says();
        assert!(has(&checked, "Rough answer") && has(&checked, "Run at Standard") && !has(&checked, "press Run"), "{checked:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// What was looked for in the tree of one case does not hide the tree of the next.
    #[test]
    fn another_case_shows_its_whole_tree() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-whole-tree-{}", std::process::id()));
        let path = dir.join("ball.fluidcraft.toml");
        std::fs::create_dir_all(&dir).unwrap();
        studio.exec("case.save", serde_json::json!({ "path": path })).unwrap();
        studio.tree_filter.text = "drag force".into();
        studio.tree_filter.mine = true;
        studio.open_case(&path);
        assert!(!studio.tree_filter.active());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// What has just happened stands once in the status bar: as the note of the moment, then as the
    /// latest line of the Output.
    #[test]
    fn a_note_stands_once_in_the_status_bar() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        studio.note("the study has ended");
        let says = |studio: &mut Studio| {
            let texts = texts_on(600.0, |ui| {
                studio.status_note(ui);
                studio.latest_line(ui);
            });
            texts.into_iter().filter(|t| t.0 == "the study has ended").count()
        };
        assert_eq!(says(&mut studio), 1);
        studio.status_note = None;
        assert_eq!(says(&mut studio), 1);
        studio.note("another");
        assert_eq!(says(&mut studio), 0);
    }

    /// An explanation longer than its strip is scrolled below its title, which stays whole.
    #[test]
    fn the_title_of_a_long_description_is_whole() {
        let mut studio = Studio::new(&eframe::CreationContext::_new_kittest(egui::Context::default()), None);
        studio.strip_term = Some("Filter");
        let mut bottom = 0.0;
        let texts = texts_on(320.0, |ui| {
            bottom = ui.max_rect().bottom();
            studio.description_strip(ui);
        });
        let title = texts.iter().find(|t| t.0 == "Filter").expect("a title");
        assert!(title.1.y >= bottom - STRIP_HEIGHT, "the title starts at {}, the strip at {}", title.1.y, bottom - STRIP_HEIGHT);
    }

    /// A steady run saves its fields every so many iterations: it has no time to simulate.
    #[test]
    fn a_steady_run_saves_its_fields_by_the_iteration() {
        use fluidcraft_case::results::{SaveFieldsSettings, SaveUnit};
        let a = SaveFieldsSettings { every: 50.0, unit: SaveUnit::Steps, keep: 10 };
        let says = |steady: bool, word: &str| texts_on(300.0, |ui| grid(ui, &mut |ui| assert_eq!(save_fields_row(ui, a, steady), None))).iter().any(|t| t.0 == word);
        assert!(says(true, "iterations") && !says(true, "steps"));
        assert!(says(false, "steps") && !says(false, "iterations"));
    }

    /// The tests of the panels go by [`past_the_edge`]: it finds the faults that cut nothing off too.
    #[test]
    fn a_text_over_another_and_a_unit_twice_are_found() {
        let found = |panel: Draw| past_the_edge(|ui| panel(ui)).join("\n");
        // a row of a panel that goes on for some lines: only [`in_row`] makes room for them
        let sides = |ui: &mut egui::Ui, wrap: &dyn Fn(&mut egui::Ui, Draw)| {
            grid(ui, &mut |ui| {
                field(ui, "Sides");
                wrap(ui, &|ui| (0..14).for_each(|i| drop(ui.button(format!("side {i}")))));
                ui.end_row();
                field(ui, "Next");
                ui.label("the row below");
                ui.end_row();
            });
        };
        assert!(found(&|ui| sides(ui, &|ui, row| drop(ui.horizontal_wrapped(row)))).contains("written over each other"));
        assert_eq!(found(&|ui| sides(ui, &|ui, row| drop(in_row(ui, row)))), "");
        // a number without a unit, and what follows it
        let radiative = |ui: &mut egui::Ui, unit: Draw| {
            drop(in_row(ui, |ui| {
                ui.label("0.35");
                unit(ui);
                ui.weak("Auto");
            }))
        };
        assert_eq!(found(&|ui| radiative(ui, &|ui| drop(ui.weak("")))), "\"0.35\" and \"Auto\" are written over each other");
        assert_eq!(found(&|ui| radiative(ui, &|ui| unit_after(ui, ""))), "");
        // a unit once and twice, in the number's own text or after it
        for number in ["0.2 m", "m"] {
            let size = |ui: &mut egui::Ui, again: bool| {
                ui.horizontal(|ui| {
                    ui.label(number);
                    if again {
                        unit_after(ui, "m");
                    }
                });
            };
            assert_eq!(found(&|ui| size(ui, true)), format!("\"{number}\" has another \"m\" after it"));
            assert_eq!(found(&|ui| size(ui, false)), "");
        }
    }
}
