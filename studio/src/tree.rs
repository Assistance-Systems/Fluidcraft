//! The simulation tree: every object of a case as a node, from geometry through physics,
//! meshes and solver to stopping criteria, reports, plots and scenes. Click a node to show
//! its properties, double-click a plot or scene to open it as a tab, and right-click a node
//! or folder for what can be done with it: the same menu, in the same order, for every node
//! ([`crate::nodeactions`]), whose keys (F2, Del, Ctrl+D, …) work on the selected node.
//!
//! The tree only produces [`Command`]s; the app applies them. Changes to the case are
//! [`Edit`]s from the core library, so other front ends can make the same changes.
//!
//! To add a node type: give it a [`NodeId`] (a fixed node, or an object in a list of the
//! [`Case`]) with a tree path, draw it in [`tree`] with [`leaf`], give its path what it can do
//! in [`fluidcraft_api::nodeactions`] (its menu, keys and `node.actions` come from there), and
//! add its properties in the app.

use eframe::egui::{self, RichText};
use fluidcraft::case::{
    Case, Edit, Kind, Logic, MeshKind, MeshSpec, Monitor, PolySource, Report, ReportKind, Scene, SceneKind, SolverMethod, StopCriterion, StopKind, XAxis,
};
use crate::nodeactions::{new_menu, Slot, State};
use fluidcraft::case::{CaseIssue, Severity};
use fluidcraft::parts::PartSource;
use serde_json::json;
use fluidcraft::reports::{CopAxis, CopPlane, ForcePart, SystemQuantity};

/// A node of the tree. Objects in lists are named by kind and name, which stays valid when
/// other objects are added, moved or deleted.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum NodeId {
    /// The wind tunnel's one STL part (a case without parts).
    Part,
    /// One of the wind tunnel's parts (`[[tunnel.parts]]`), by name.
    TunnelPart(String),
    /// A surface of a part (Geometry > Parts > part > Surfaces), by part and surface name.
    PartSurface(String, String),
    Solver,
    /// A child of the solver: its time stepping, flow, turbulence or energy numerics.
    SolverPart(fluidcraft_case::numerics::SolverPart),
    Obj(Kind, String),
    /// A surface control of an automated mesh: (mesh, control).
    MeshControl(String, String),
    /// A refinement zone of an automated mesh: (mesh, zone).
    MeshZone(String, String),
    /// A displayer of a field scene: (scene, index in its displayers).
    Displayer(String, usize),
    /// Tools > Render test: a made-up scene that shows what the 3D view draws.
    RenderTest,
    /// The Report values tab: every report's latest value, mean, minimum and maximum in a table.
    ReportValues,
    /// The Runs tab: the case's runs, with their answers and what was changed from one to the next.
    Runs,
    /// The Study tab: several values of the case's inputs, and what each gave.
    Study,
    /// A folder's objects in one table, as a tab (the folder's tree path:
    /// [`crate::foldertable`]).
    Table(String),
    /// A node of the setup tree (cases that are not the plain wind tunnel).
    Setup(crate::setuptree::SetupNode),
    /// A group folder inside a tree folder (`reports/group:Forces`): its tree folder path and the group's name.
    Group(String, String),
}

impl NodeId {
    pub fn obj(kind: Kind, name: &str) -> NodeId {
        NodeId::Obj(kind, name.to_string())
    }

    pub fn label(&self) -> String {
        match self {
            NodeId::Part => "Part".into(),
            NodeId::TunnelPart(n) => n.clone(),
            NodeId::PartSurface(_, n) => n.clone(),
            NodeId::Solver => "Solver".into(),
            NodeId::SolverPart(p) => p.label().into(),
            NodeId::Obj(_, n) => n.clone(),
            NodeId::MeshControl(_, n) | NodeId::MeshZone(_, n) => n.clone(),
            NodeId::Displayer(_, i) => format!("Displayer {}", i + 1),
            NodeId::RenderTest => "Render test".into(),
            NodeId::ReportValues => "Report values".into(),
            NodeId::Runs => "Runs".into(),
            NodeId::Study => "Study".into(),
            NodeId::Table(f) => format!("Table: {}", table_title(f)),
            NodeId::Setup(s) => s.label(),
            NodeId::Group(_, g) => g.clone(),
        }
    }

    /// The node's tree path, the one the case's issues and `value.list` use, e.g.
    /// `regions/Tunnel/Inlet` or `reports/Drag force`. The wind tunnel's part stands for the
    /// part its template makes ("Part"); its material, physics, region and boundaries are the
    /// setup's own nodes.
    pub fn path(&self) -> String {
        match self {
            NodeId::Part => "geometry/Part".into(),
            NodeId::TunnelPart(n) => format!("geometry/parts/{n}"),
            NodeId::PartSurface(p, n) => format!("geometry/parts/{p}/surfaces/{n}"),
            NodeId::Solver => "solvers/solver".into(),
            NodeId::SolverPart(p) => format!("solvers/solver/{}", p.id()),
            NodeId::Obj(k, n) => format!("{}/{n}", folder_of(*k)),
            NodeId::MeshControl(m, n) => format!("meshes/{m}/controls/{n}"),
            NodeId::MeshZone(m, n) => format!("meshes/{m}/zones/{n}"),
            NodeId::Displayer(s, i) => format!("scenes/{s}/displayers/{i}"),
            NodeId::RenderTest => "tools/render_test".into(),
            NodeId::ReportValues => "reports/values".into(),
            NodeId::Runs => "runs".into(),
            NodeId::Study => "study".into(),
            NodeId::Table(f) => format!("{f}/table"),
            NodeId::Setup(s) => s.path(),
            NodeId::Group(f, g) => group_path(f, g),
        }
    }

    /// Nodes that open as a tab in the work area.
    pub fn is_view(&self) -> bool {
        matches!(self, NodeId::Obj(Kind::Monitor | Kind::Scene | Kind::Table, _) | NodeId::ReportValues | NodeId::Runs | NodeId::Study | NodeId::Table(_))
    }

    /// Whether its tab shows a run of `case` as it goes: the flow, or a plot or the values of its
    /// reports.
    pub fn shows_a_run(&self, case: &Case) -> bool {
        match self {
            NodeId::Obj(Kind::Scene, n) => {
                case.scenes.by_name(n).is_some_and(|s| matches!(s.kind, SceneKind::Field(_) | SceneKind::VelocityHorizontal | SceneKind::VelocityVertical))
            }
            NodeId::Obj(Kind::Monitor, _) | NodeId::ReportValues | NodeId::Runs | NodeId::Study => true,
            _ => false,
        }
    }

    /// Whether the node still exists in `case`.
    pub fn exists(&self, case: &Case) -> bool {
        match self {
            NodeId::Obj(Kind::Mesh, n) => case.meshes.find(n).is_some(),
            NodeId::MeshControl(m, n) => surface_controls_of(case, m).is_some_and(|c| c.iter().any(|c| &c.name == n)),
            NodeId::MeshZone(m, n) => zones_of(case, m).is_some_and(|z| z.iter().any(|z| &z.name == n)),
            NodeId::Displayer(s, i) => field_scene_of(case, s).is_some_and(|f| *i < f.displayers.len()),
            NodeId::Obj(Kind::Stop, n) => case.stopping.find(n).is_some(),
            NodeId::Obj(Kind::Report, n) => case.reports.find(n).is_some(),
            NodeId::Obj(Kind::Monitor, n) => case.monitors.find(n).is_some(),
            NodeId::Obj(Kind::Scene, n) => case.scenes.find(n).is_some(),
            NodeId::Obj(Kind::DerivedPart, n) => case.derived_parts.find(n).is_some(),
            NodeId::Obj(Kind::FieldFunction, n) => case.field_functions.find(n).is_some(),
            NodeId::Obj(Kind::Parameter, n) => case.parameters.find(n).is_some(),
            NodeId::Obj(Kind::Table, n) => case.tables.find(n).is_some(),
            NodeId::Solver | NodeId::ReportValues | NodeId::Runs | NodeId::Study => true,
            NodeId::SolverPart(p) => case.solver_parts().contains(p),
            NodeId::Table(f) => fluidcraft_api::foldertable::has_table(case, f),
            NodeId::Group(f, g) => fluidcraft_api::groups::groups(case, f).contains(g) && (f.starts_with("regions/") || !crate::setuptree::is_setup_case(case)),
            // a tunnel made of parts shows them as its parts in either tree, not as setup parts
            NodeId::Setup(crate::setuptree::SetupNode::Part(_)) if !case.tunnel.parts.is_empty() => false,
            // the wind tunnel's tree shows its part as the tunnel's
            NodeId::Setup(s @ crate::setuptree::SetupNode::Part(_)) => crate::setuptree::is_setup_case(case) && s.exists(&case.setup),
            // materials, physics, regions, boundaries and far-field noise are in either tree
            NodeId::Setup(s) => s.exists(&case.setup),
            NodeId::TunnelPart(n) => case.tunnel.parts.iter().any(|p| &p.name == n),
            NodeId::PartSurface(p, n) => fluidcraft_api::nodeactions::part_surfaces(case, p).is_some_and(|l| l.contains(n)),
            // a case with parts shows them instead of its one part
            NodeId::Part => !crate::setuptree::is_setup_case(case) && case.tunnel.parts.is_empty(),
            _ => !crate::setuptree::is_setup_case(case),
        }
    }
}

/// A folder's title for its table's tab: "Boundaries of Tunnel", "Reports".
fn table_title(folder: &str) -> String {
    match folder {
        "reports" => "Reports".into(),
        "stopping" => "Stopping criteria".into(),
        "meshes" => "Meshes".into(),
        f => match f.strip_prefix("regions/").and_then(|r| r.strip_suffix("/boundaries")) {
            Some(r) => format!("Boundaries of {r}"),
            None => f.to_string(),
        },
    }
}

/// The path of group `group` in tree folder `folder` (`reports/group:Forces`).
pub fn group_path(folder: &str, group: &str) -> String {
    fluidcraft_api::groups::path(folder, group)
}

fn folder_of(k: Kind) -> &'static str {
    match k {
        Kind::Mesh => "meshes",
        Kind::Stop => "stopping",
        Kind::Report => "reports",
        Kind::Monitor => "plots",
        Kind::Scene => "scenes",
        Kind::FieldFunction => "field_functions",
        Kind::DerivedPart => "derived_parts",
        Kind::Parameter => "parameters",
        Kind::Table => "tables",
    }
}

/// Something the user asked for in the tree.
pub enum Command {
    /// Select the node alone.
    Select(NodeId),
    /// Ctrl+click: add the node to the nodes selected together, or take it away.
    SelectToggle(NodeId),
    /// Shift+click: select the nodes of its folder from the last one clicked to it.
    SelectRange(NodeId),
    Open(NodeId),
    /// Double-click: select the node and do its default action (open a view, go to its first field).
    Activate(NodeId),
    /// Change the case.
    Edit(Edit),
    StartRename(NodeId),
    FinishRename(NodeId, String),
    CancelRename,
    ImportStl,
    /// Pick a mesh file and add it as a mesh.
    ImportMesh,
    /// The NACA airfoil window (2D mesh).
    NewAirfoil,
    /// Generate mesh: make this mesh, keep it with the case and show it.
    GenerateMesh(String),
    /// Clear generated mesh: forget the mesh kept with this mesh object.
    ClearMesh(String),
    /// Check mesh: make or read this mesh as a run would and check its quality (`mesh.check`).
    CheckMesh(String),
    /// Write this mesh for ParaView (a `.vtu` file), or with `true` as an OpenFOAM `polyMesh` folder.
    ExportMesh(String, bool),
    /// Write the HTML report of the case and its run, and open it.
    CreateReport,
    /// Run a command of the command layer (id, parameters), as an agent would, and select the
    /// node its result names.
    Exec(String, serde_json::Value),
    /// Add a field scene made from a starting point, placed around the part, and open it.
    NewFieldScene(crate::scene_editor::Starter),
    /// Add a derived part placed around the part.
    NewDerivedPart(crate::derived_parts::NewPart),
    /// Add a field scene that shows this derived part, and open it.
    ShowPartInScene(String),
    /// Show in scene: run this command of the command layer (`scene.add` of a new scene, or
    /// `scene.add_displayer`) with its parameters, then open the scene with the new displayer
    /// chosen in its editor.
    ShowInScene(String, serde_json::Value),
    /// Open the Render in Blender window on this scene.
    RenderInBlender(String),
    /// Pick a file for a part: an STL, 3MF or STEP file, or a SolidCraft design with `design`. It
    /// becomes a new part, or the new source of the part named.
    PickPartFile { part: Option<String>, design: bool },
    /// Open the parameter-study window with this part value (`Part/value`) as an input.
    StudyPart(String),
    /// Open the Models window of this physics.
    Models(String),
    /// Copy these objects (tree paths) to the clipboard (`clipboard.copy`).
    Copy(Vec<String>),
    /// Paste what the clipboard holds (`clipboard.paste` with these parameters: the region).
    Paste(serde_json::Value),
    /// Paste values: the settings the clipboard holds onto the selected node or nodes (`clipboard.paste_values`).
    PasteValues,
    /// Paste view: look from the camera the clipboard holds, in the field scene of this name.
    PasteView(String),
    /// Open the glossary at this word (What is this?).
    Explain(String),
    /// Open Tools > Field functions.
    OpenFieldFunctions,
    /// Pick a TOML file of field functions and import them (`field_function.import`).
    ImportFieldFunctions,
    /// Pick a CSV file and import it as a table (`table.import`).
    ImportTable,
    /// Pick a TOML file and export the case's field functions to it (`field_function.export`).
    ExportFieldFunctions,
    /// Pick a CSV file of points (X, Y, Z) and add a point probe of a field at each of them
    /// (`report.probe_set`): a probe set.
    ProbeSetFromFile,
    /// Print a report's value to the Output panel ("Drag force = 12.31 N (run 3, step 4000)").
    ShowReportValue(String),
    /// Open a dialog of the setup tree, such as Copy conditions to....
    Dialog(crate::setupdialogs::Open),
    /// Read a table's rows again from the solution and show them in its tab (Extract).
    ExtractTable(String),
    /// Pick a CSV file and write a table's rows to it (Export CSV…).
    ExportTable(String),
    /// Expand all (true) or Collapse all (false) folders of the tree.
    FoldAll(bool),
}

/// What the tree needs to know besides the case.
pub struct TreeState<'a> {
    pub selected: &'a NodeId,
    /// Node being renamed and the text typed so far.
    pub renaming: &'a mut Option<(NodeId, String)>,
    /// Focus the rename box on this frame.
    pub focus_rename: bool,
    pub has_part: bool,
    /// A run is going: the set-up (geometry, physics, meshes, solver) is locked.
    pub busy: bool,
    /// Scroll the selected node into view on this frame.
    pub reveal: bool,
    /// The latest check of the case: colours nodes red (blocks a run), yellow (worth a look)
    /// or green.
    pub issues: &'a [CaseIssue],
    /// What to show next to each mesh: its cells, and whether its generated mesh is out of date.
    pub meshes: &'a std::collections::HashMap<String, crate::meshstatus::Badge>,
    /// The filter and the keys ([`crate::treefilter`]): what to show, and where to record the
    /// nodes and headers drawn. None: the whole tree, nothing recorded.
    pub pass: Option<&'a mut crate::treefilter::Pass>,
}

impl TreeState<'_> {
    /// Whether the filter is on.
    pub(crate) fn filtering(&self) -> bool {
        self.pass.as_ref().is_some_and(|p| p.filtering())
    }

    /// Whether `node` shows: always without a filter, else when it keeps the node or one in it.
    pub(crate) fn shows(&self, node: &NodeId) -> bool {
        self.pass.as_ref().is_none_or(|p| p.shows(node))
    }

    /// Whether a folder holding tree path `path` shows: the filter keeps something in it.
    pub(crate) fn covers(&self, path: &str) -> bool {
        self.pass.as_ref().is_none_or(|p| p.covers(path))
    }

    /// A folder's header, under `salt`; with the filter on, under an id of its own and open at
    /// first, so the tree's own open and closed folders come back as they were.
    pub(crate) fn header(&self, h: egui::CollapsingHeader, salt: impl std::hash::Hash + std::fmt::Debug) -> egui::CollapsingHeader {
        if self.filtering() {
            h.id_salt((salt, "filtered")).default_open(true)
        } else {
            // Expand all / Collapse all and the open folders a case remembers (crate::folds)
            let key = crate::folds::key(&salt);
            let (generation, start) = crate::folds::with(|f| (f.generation, f.initial(&key)));
            let h = if generation > 0 { h.id_salt((salt, generation)) } else { h.id_salt(salt) };
            match start {
                Some(o) => h.default_open(o),
                None => h,
            }
        }
    }

    /// Record a header drawn, for the keys: the folder or node of tree path `path`.
    pub(crate) fn header_drawn(&mut self, path: &str, id: egui::Id) {
        if let Some(p) = self.pass.as_mut() {
            p.header(path, id);
        }
    }

    /// Record that `node`'s children are under the header of tree path `path`, open or not.
    pub(crate) fn folds(&mut self, node: &NodeId, path: &str, open: bool) {
        if let Some(p) = self.pass.as_mut() {
            p.folds(node, path, open);
        }
    }
}

/// Status of a node or folder path from the issues: red, yellow, or green.
pub fn status_of(issues: &[CaseIssue], path: &str) -> Severity {
    CaseIssue::status(issues, &path.into()).filter(|s| *s != Severity::Info).unwrap_or(Severity::Info)
}

/// The issues that belong to a node: those at its path or below it (a physics model of the
/// setup tree shows only its continuum's issues about that model).
pub fn issues_at<'a>(issues: &'a [CaseIssue], node: &NodeId) -> Vec<&'a CaseIssue> {
    match node {
        NodeId::Setup(s) => crate::setuptree::issues_at(issues, s),
        n => {
            let p = n.path().into();
            issues.iter().filter(|i| i.node.starts_with(&p)).collect()
        }
    }
}

/// The colour of a node: its worst issue that is not just a tip.
pub(crate) fn node_status(issues: &[CaseIssue], node: &NodeId) -> Severity {
    issues_at(issues, node).iter().map(|i| i.severity).filter(|s| *s != Severity::Info).max().unwrap_or(Severity::Info)
}

pub fn status_color(s: Severity) -> egui::Color32 {
    match s {
        Severity::Error => crate::preflight::ERR,
        Severity::Warning => crate::preflight::WARN,
        Severity::Info => crate::preflight::OK,
    }
}

fn status_dot(ui: &mut egui::Ui, s: Severity) {
    let (r, _) = ui.allocate_exact_size(egui::vec2(10.0, 10.0), egui::Sense::hover());
    ui.painter().circle_filled(r.center(), 3.5, status_color(s));
}

/// The tick after a stopping criterion the run meets now, painted (the tree's font has no ✓).
fn tick(ui: &mut egui::Ui) {
    let (r, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), egui::Sense::hover());
    let (c, s) = (r.center(), 4.0);
    let points = vec![c + egui::vec2(-s, 0.0), c + egui::vec2(-0.3 * s, 0.8 * s), c + egui::vec2(s, -0.8 * s)];
    ui.painter().add(egui::Shape::line(points, egui::Stroke::new(1.8, crate::preflight::OK)));
}

thread_local! {
    /// Flow-through time of the case as set up, s, for sensible defaults in new criteria.
    static PASS_TIME: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
}

/// Tell the tree the case's flow-through time (s), used for new criteria's defaults.
pub fn set_pass_time(t: Option<f64>) {
    PASS_TIME.with(|c| c.set(t));
}

/// The case's flow-through time (s), as last told.
pub fn pass_time() -> Option<f64> {
    PASS_TIME.with(|c| c.get())
}

thread_local! {
    /// The stopping criteria the run met at its latest check, ticked.
    static MET: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Tell the tree which stopping criteria the run meets now.
pub fn set_met(names: Vec<String>) {
    MET.with(|c| *c.borrow_mut() = names);
}

thread_local! {
    /// The value of each report that has one, by name, drawn after its name.
    static VALUES: std::cell::RefCell<std::collections::HashMap<String, crate::answer::Value>> = std::cell::RefCell::new(Default::default());
}

/// Tell the tree the reports' values now.
pub fn set_values(values: std::collections::HashMap<String, crate::answer::Value>) {
    VALUES.with(|c| *c.borrow_mut() = values);
}

thread_local! {
    /// How many runs the case has.
    static RUNS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The name of the case's last parameter study.
    static STUDY: std::cell::RefCell<Option<String>> = const { std::cell::RefCell::new(None) };
}

/// Tell the tree how many runs the case has now, and what its last study is called.
pub fn set_runs(n: usize, study: Option<String>) {
    RUNS.with(|c| c.set(n));
    STUDY.with(|c| *c.borrow_mut() = study);
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// Everything a part of the tree needs while it is drawn.
struct Cx<'a, 'b> {
    case: &'a Case,
    st: &'a mut TreeState<'b>,
    out: Vec<Command>,
}

/// What the menus' list depends on, from the tree's state.
pub(crate) fn state(st: &TreeState) -> State {
    crate::nodeactions::state(st.busy, st.has_part)
}

/// A folder; its menu is New, Paste, what `menu` draws of its own and What is this?
/// (see [`crate::nodeactions`]).
fn folder<'a, 'b>(
    ui: &mut egui::Ui,
    cx: &mut Cx<'a, 'b>,
    id: &str,
    title: &str,
    open: bool,
    body: impl FnOnce(&mut egui::Ui, &mut Cx<'a, 'b>),
    menu: impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>),
) {
    let _ = folder_header(ui, cx, id, title, open, body, menu);
}

/// [`folder`], returning its header, for a folder that does something on a double-click; None
/// when the filter hides it.
fn folder_header<'a, 'b>(
    ui: &mut egui::Ui,
    cx: &mut Cx<'a, 'b>,
    id: &str,
    title: &str,
    open: bool,
    body: impl FnOnce(&mut egui::Ui, &mut Cx<'a, 'b>),
    mut menu: impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>),
) -> Option<egui::Response> {
    let path = match id {
        "continua" => "physics",
        "tools" => "parameters",
        "parts" => "geometry",
        _ => id,
    };
    // the filter shows a folder that holds what it keeps
    if !cx.st.covers(path) {
        return None;
    }
    let mut t = RichText::new(title).strong();
    match status_of(cx.st.issues, path) {
        Severity::Info => {}
        s => t = t.color(status_color(s)),
    }
    let r = cx.st.header(egui::CollapsingHeader::new(t).default_open(open), id).show(ui, |ui| body(ui, cx));
    cx.st.header_drawn(path, r.header_response.id);
    crate::dragdrop::target(&r.header_response, path);
    // a double-click shows its objects in one table (the Reports folder: its values)
    if r.header_response.double_clicked() && path != "reports" && fluidcraft_api::foldertable::has_table(cx.case, path) {
        cx.out.push(Command::Open(NodeId::Table(path.to_string())));
    }
    if !cx.st.filtering() {
        crate::folds::seen(&id, r.body_response.is_some());
    }
    let (case, st) = (cx.case, state(cx.st));
    r.header_response.context_menu(|ui| {
        if path == "solvers" {
            // the folder of the case's one solver offers what the solver does
            crate::nodeactions::menu(ui, case, &NodeId::Solver, st, &mut cx.out, &mut menu);
        } else {
            crate::nodeactions::folder_menu(ui, case, path, st, &mut cx.out, &mut menu);
        }
        fold_items(ui, &mut cx.out);
    });
    Some(r.header_response)
}

/// Expand all and Collapse all at the end of a folder's menu.
pub(crate) fn fold_items(ui: &mut egui::Ui, out: &mut Vec<Command>) {
    ui.separator();
    if ui.button("Expand all").on_hover_text("Open every folder of the tree").clicked() {
        out.push(Command::FoldAll(true));
        ui.close();
    }
    if ui.button("Collapse all").on_hover_text("Close every folder of the tree").clicked() {
        out.push(Command::FoldAll(false));
        ui.close();
    }
}

/// Draw one node. Returns the response so the caller can attach a context menu.
fn leaf(ui: &mut egui::Ui, node: NodeId, text: RichText, st: &mut TreeState, out: &mut Vec<Command>) -> Option<egui::Response> {
    leaf_with(ui, node, text, None, st, out)
}

/// Draw one node; on hover it explains `word` from the glossary (by default its label, for
/// fixed nodes), unless it has a problem, which it then names.
pub(crate) fn leaf_with(ui: &mut egui::Ui, node: NodeId, text: RichText, word: Option<&str>, st: &mut TreeState, out: &mut Vec<Command>) -> Option<egui::Response> {
    if let Some((n, buf)) = st.renaming.as_mut() {
        if *n == node {
            let r = ui.add(egui::TextEdit::singleline(buf).desired_width(180.0));
            if st.focus_rename {
                r.request_focus();
                ui.memory_mut(|m| m.request_focus(r.id));
            }
            let enter = ui.input(|i| i.key_pressed(egui::Key::Enter));
            let esc = ui.input(|i| i.key_pressed(egui::Key::Escape));
            if esc {
                out.push(Command::CancelRename);
            } else if r.lost_focus() || enter {
                out.push(Command::FinishRename(node, buf.clone()));
            }
            return None;
        }
    }
    // the filter hides what it does not keep
    if !st.shows(&node) {
        return None;
    }
    let status = node_status(st.issues, &node);
    let shown = text.text().to_string();
    let r = ui
        .horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 3.0;
            status_dot(ui, status);
            crate::icons::node_icon(ui, &node, word);
            ui.selectable_label(*st.selected == node || crate::selection::has(&node), text)
        })
        .inner;
    // picked up and dropped on (crate::dragdrop)
    let r = crate::dragdrop::row(r, &node);
    let word = match (word, &node) {
        (Some(w), _) => Some(w.to_string()),
        (None, NodeId::Obj(..) | NodeId::Setup(_)) => None,
        (None, n) => Some(n.label()),
    };
    let r = match issues_at(st.issues, &node).into_iter().find(|i| i.severity != Severity::Info) {
        Some(i) => r.on_hover_text(&i.message),
        None => match word.as_deref().and_then(fluidcraft_api::glossary::lookup) {
            Some(t) => crate::help::explained(r, t),
            None => r,
        },
    };
    // F1 over a node explains what kind of thing it is
    crate::help::node(&r, &node);
    if st.reveal && *st.selected == node {
        r.scroll_to_me(None);
    }
    if let Some(p) = st.pass.as_mut() {
        p.drawn(&node, &shown);
    }
    if r.double_clicked() {
        out.push(Command::Activate(node));
    } else if r.clicked() || r.secondary_clicked() {
        // Ctrl+click and Shift+click select several (crate::selection)
        out.extend(crate::selection::click(ui, node, r.secondary_clicked()));
    }
    Some(r)
}

pub(crate) fn item(ui: &mut egui::Ui, text: &str, cmd: Command, out: &mut Vec<Command>) {
    if ui.button(text).clicked() {
        out.push(cmd);
    }
}

fn edit(ui: &mut egui::Ui, text: &str, e: Edit, out: &mut Vec<Command>) {
    item(ui, text, Command::Edit(e), out);
}

// ---- "New …" menus, shared by folders and their objects

fn new_mesh_menu(ui: &mut egui::Ui, case: &Case, out: &mut Vec<Command>) {
    let cells = case.lattice_cells().unwrap_or(case.tunnel.cells);
    let add = |ui: &mut egui::Ui, text: &str, kind: MeshKind, out: &mut Vec<Command>| {
        edit(ui, text, Edit::AddMesh { mesh: MeshSpec::new(kind.default_name(), kind) }, out);
    };
    ui.label(RichText::new("Lattice Boltzmann").weak());
    add(ui, "Lattice (uniform grid)", MeshKind::Lattice { cells }, out);
    ui.separator();
    ui.label(RichText::new("Finite volume").weak());
    add(ui, "Automated mesh (hex-dominant + prism layers)", MeshKind::Polyhedral { source: PolySource::automated() }, out);
    add(ui, "Block mesh (an empty box, without the parts)", MeshKind::Polyhedral { source: PolySource::Block { cells: [64, 32, 32] } }, out);
    item(ui, "Import mesh file (Gmsh, OpenFOAM)…", Command::ImportMesh, out);
    item(ui, "NACA airfoil, 2D…", Command::NewAirfoil, out);
}

/// The cells of a mesh after its name (grey when planned, not made) and a warning sign when its
/// generated mesh is out of date, each saying more on hover.
fn mesh_badge(ui: &mut egui::Ui, b: &crate::meshstatus::Badge) {
    if b.making {
        ui.add(egui::Spinner::new().size(10.0));
        ui.weak("generating…");
        return;
    }
    if let Some(c) = &b.cells {
        let t = RichText::new(format!("· {c}"));
        ui.label(if b.planned || b.stale.is_some() { t.weak() } else { t }).on_hover_text(&b.detail);
    }
    if let Some(w) = &b.stale {
        // a ring (the font has no warning sign)
        let (r, resp) = ui.allocate_exact_size(egui::vec2(10.0, 10.0), egui::Sense::hover());
        ui.painter().circle_stroke(r.center(), 3.5, egui::Stroke::new(1.5, crate::preflight::WARN));
        resp.on_hover_text(w);
    }
}

/// What can be done with a mesh's mesh: generate it (when `can_make`), clear it, show it (Export mesh is
/// a node action of the mesh, `mesh.export`). A lattice is laid out by its solver at each run,
/// so it only shows.
pub(crate) fn mesh_actions(ui: &mut egui::Ui, m: &MeshSpec, can_make: bool, running: bool, out: &mut Vec<Command>) {
    let keeps = matches!(m.kind, MeshKind::Polyhedral { .. });
    let label = if keeps { "Generate mesh" } else { "Show the lattice" };
    let tip = if keeps {
        "Make this mesh now and keep it with the case, so runs use it instead of meshing again"
    } else {
        "Lay out the lattice now and show it; the solver lays it out again at the start of each run"
    };
    let why = if running { "Stop the run before changing the mesh" } else { "Import a part first, or wait for the mesh being made" };
    if ui.add_enabled(can_make && !running, egui::Button::new(label)).on_hover_text(tip).on_disabled_hover_text(why).clicked() {
        out.push(Command::GenerateMesh(m.name.clone()));
    }
    let why = if running { "Stop the run before changing the mesh" } else { "No generated mesh to clear" };
    let r = ui.add_enabled(!running && m.generated.is_some(), egui::Button::new("Clear generated mesh")).on_disabled_hover_text(why);
    if r.on_hover_text("Forget the generated mesh: the next run meshes first (Ctrl+Z brings it back)").clicked() {
        out.push(Command::ClearMesh(m.name.clone()));
    }
    let kind = SceneKind::Mesh { mesh: m.name.clone(), also: vec![] };
    edit(ui, "Show in a new scene", Edit::AddScene { scene: Scene::new(kind.default_name(), kind) }, out);
}

/// The field scene `name`.
pub(crate) fn field_scene_of<'a>(case: &'a Case, name: &str) -> Option<&'a fluidcraft_case::scene::FieldScene> {
    match &case.scenes.by_name(name)?.kind {
        SceneKind::Field(f) => Some(f),
        _ => None,
    }
}

/// A field scene's displayers under it: a folder with a node for each and an eye that shows or
/// hides it (`object.set` on the scene, so Ctrl+Z brings it back). Selecting one shows its
/// properties in the scene's editor.
fn displayers(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>, scene: &str, f: &fluidcraft_case::scene::FieldScene) {
    let path = format!("scenes/{scene}/displayers");
    if !st.covers(&path) {
        return;
    }
    let title = format!("Displayers ({})", f.displayers.len());
    let reveal = st.reveal && matches!(st.selected, NodeId::Displayer(s, _) if s == scene);
    ui.indent(("displayers of", scene), |ui| {
        let header = st.header(egui::CollapsingHeader::new(title).default_open(false), ("displayers", scene));
        let r = header.open(reveal.then_some(true)).show(ui, |ui| {
            for (i, d) in f.displayers.iter().enumerate() {
                let node = NodeId::Displayer(scene.to_string(), i);
                let text = if d.visible { RichText::new(&d.name) } else { RichText::new(&d.name).weak() };
                let row = ui
                    .horizontal(|ui| {
                        let mut on = d.visible;
                        let eye = ui.checkbox(&mut on, "").on_hover_text(if d.visible { "Shown in the scene: click to hide it" } else { "Hidden: click to show it in the scene" });
                        if eye.changed() {
                            let p = fluidcraft_api::nodeactions::actions(case, &node.path(), State::default())
                                .and_then(|l| l.into_iter().find(|a| a.label == "Hide" || a.label == "Show"))
                                .and_then(|a| a.command.zip(a.params));
                            if let Some((id, p)) = p {
                                out.push(Command::Exec(id, p));
                            }
                        }
                        leaf_with(ui, node.clone(), text, Some("Displayer"), st, out)
                    })
                    .inner;
                if let Some(r) = row {
                    let (sta, o) = (state(st), &mut *out);
                    r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, sta, o, &mut crate::nodeactions::none));
                }
            }
        });
        let id = r.header_response.id;
        st.header_drawn(&path, id);
        let open = egui::collapsing_header::CollapsingState::load(ui.ctx(), id).is_some_and(|s| s.is_open());
        st.folds(&NodeId::obj(Kind::Scene, scene), &path, open);
    });
}

/// The surface controls of automated mesh `mesh`; `None` for any other mesh, and for the
/// automated mesh of a lifeboat drop, which meshes from its region's sea plan.
pub(crate) fn surface_controls_of<'a>(case: &'a Case, mesh: &str) -> Option<&'a [fluidcraft::case::SurfaceControl]> {
    match &case.meshes.by_name(mesh)?.kind {
        MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } if !case.meshes_from_sea_plan() => Some(&controls.surfaces),
        _ => None,
    }
}

/// An automated mesh's surface controls under it: a folder with a node for each, New surface
/// control in its menu, and Rename and Delete in each control's.
fn surface_controls(ui: &mut egui::Ui, cx: &mut Cx, mesh: &str, controls: &[fluidcraft::case::SurfaceControl]) {
    let path = format!("meshes/{mesh}/controls");
    if !cx.st.covers(&path) {
        return;
    }
    let title = match controls.len() {
        0 => "Surface controls".to_string(),
        n => format!("Surface controls ({n})"),
    };
    // a control just made or picked elsewhere is shown
    let reveal = cx.st.reveal && matches!(cx.st.selected, NodeId::MeshControl(m, _) if m == mesh);
    ui.indent(("surface controls of", mesh), |ui| {
        let header = cx.st.header(egui::CollapsingHeader::new(title).default_open(true), ("surface controls", mesh));
        let r = header.open(reveal.then_some(true)).show(ui, |ui| {
            if controls.is_empty() {
                ui.weak("none (right-click: New surface control)");
            }
            for c in controls {
                let node = NodeId::MeshControl(mesh.to_string(), c.name.clone());
                let Some(r) = leaf_with(ui, node.clone(), RichText::new(&c.name), Some("Surface control"), cx.st, &mut cx.out) else { continue };
                let (case, st, o) = (cx.case, state(cx.st), &mut cx.out);
                r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, st, o, &mut crate::nodeactions::none));
            }
        });
        // the mesh's children are under this header
        let id = r.header_response.id;
        cx.st.header_drawn(&path, id);
        let open = egui::collapsing_header::CollapsingState::load(ui.ctx(), id).is_some_and(|s| s.is_open());
        cx.st.folds(&NodeId::obj(Kind::Mesh, mesh), &path, open);
        let h = match fluidcraft_api::glossary::lookup("Surface control") {
            Some(t) => r.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t)),
            None => r.header_response,
        };
        let (case, st) = (cx.case, state(cx.st));
        h.context_menu(|ui| crate::nodeactions::folder_menu(ui, case, &format!("meshes/{mesh}/controls"), st, &mut cx.out, &mut crate::nodeactions::none));
    });
}

/// The refinement zones of automated mesh `mesh`; `None` for any other mesh, and for the
/// automated mesh of a lifeboat drop, which meshes from its region's sea plan.
pub(crate) fn zones_of<'a>(case: &'a Case, mesh: &str) -> Option<&'a [fluidcraft::case::MeshZone]> {
    match &case.meshes.by_name(mesh)?.kind {
        MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } if !case.meshes_from_sea_plan() => Some(zones),
        _ => None,
    }
}

/// The physics zones of the region the automated mesh is made for that ask it for finer cells
/// ("Refine the mesh here"), as (region, zone): the mesh lists them greyed under its refinement
/// zones.
pub(crate) fn linked_zones(case: &Case) -> Vec<(String, String)> {
    let Some(r) = case.setup.regions.get(0) else { return vec![] };
    r.zones.iter().filter(|z| z.shape.problem().is_none() && z.refine.refines(&z.model)).map(|z| (r.name.clone(), z.name.clone())).collect()
}

/// An automated mesh's refinement zones under it: a folder with a node for each (selecting one
/// draws it in the geometry and mesh scenes), New refinement zone in its menu, and Rename,
/// Duplicate and Delete in each zone's; then, greyed, "from physics zone X" for each physics
/// zone that asks for finer cells, which goes to that zone.
fn refinement_zones(ui: &mut egui::Ui, cx: &mut Cx, mesh: &str, zones: &[fluidcraft::case::MeshZone]) {
    let path = format!("meshes/{mesh}/zones");
    if !cx.st.covers(&path) {
        return;
    }
    let linked = linked_zones(cx.case);
    let title = match zones.len() + linked.len() {
        0 => "Refinement zones".to_string(),
        n => format!("Refinement zones ({n})"),
    };
    // a zone just made or picked elsewhere is shown
    let reveal = cx.st.reveal && matches!(cx.st.selected, NodeId::MeshZone(m, _) if m == mesh);
    ui.indent(("refinement zones of", mesh), |ui| {
        let header = cx.st.header(egui::CollapsingHeader::new(title).default_open(true), ("refinement zones", mesh));
        let r = header.open(reveal.then_some(true)).show(ui, |ui| {
            if zones.is_empty() && linked.is_empty() {
                ui.weak("none (right-click: New refinement zone)");
            }
            for z in zones {
                let node = NodeId::MeshZone(mesh.to_string(), z.name.clone());
                let Some(r) = leaf_with(ui, node.clone(), RichText::new(&z.name), Some("Refinement zone"), cx.st, &mut cx.out) else { continue };
                let (case, st, o) = (cx.case, state(cx.st), &mut cx.out);
                r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, st, o, &mut crate::nodeactions::none));
            }
            // set on the physics zone, so a link to it rather than a zone of the mesh's own
            for (region, zone) in &linked {
                let node = NodeId::Setup(crate::setuptree::SetupNode::Zone(region.clone(), zone.clone()));
                if !cx.st.shows(&node) {
                    continue;
                }
                let r = ui.add(egui::Label::new(RichText::new(format!("from physics zone {zone}")).weak()).sense(egui::Sense::click()));
                if r.on_hover_text("Refine the mesh here is set on the physics zone: click to go to it").clicked() {
                    cx.out.push(Command::Select(node));
                }
            }
        });
        // the mesh's children are under this header
        let id = r.header_response.id;
        cx.st.header_drawn(&path, id);
        let open = egui::collapsing_header::CollapsingState::load(ui.ctx(), id).is_some_and(|s| s.is_open());
        cx.st.folds(&NodeId::obj(Kind::Mesh, mesh), &path, open);
        let h = match fluidcraft_api::glossary::lookup("Refinement zone") {
            Some(t) => r.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t)),
            None => r.header_response,
        };
        let (case, st) = (cx.case, state(cx.st));
        h.context_menu(|ui| crate::nodeactions::folder_menu(ui, case, &path, st, &mut cx.out, &mut crate::nodeactions::none));
    });
}

fn new_stop_menu(ui: &mut egui::Ui, case: &Case, out: &mut Vec<Command>) {
    let add = |ui: &mut egui::Ui, text: &str, kind: StopKind, out: &mut Vec<Command>| edit(ui, text, Edit::AddStop { criterion: StopCriterion::new(kind) }, out);
    let pass = PASS_TIME.with(|c| c.get()).unwrap_or(1.0);
    add(ui, "Physical time", StopKind::PhysicalTime { seconds: (3.0 * pass * 1e4).round() / 1e4 }, out);
    add(ui, "Flow-throughs", StopKind::FlowThroughs { passes: 3.0 }, out);
    add(ui, "Maximum steps", StopKind::Steps { steps: 10_000 }, out);
    add(ui, "Wall-clock time", StopKind::WallTime { seconds: 3600.0 }, out);
    add(ui, "Residuals below…", StopKind::Residual { equations: vec![], below: fluidcraft::case::RESIDUAL_LIMIT }, out);
    add(ui, "Maximum inner iterations", StopKind::MaxInnerIterations { iterations: fluidcraft::case::MAX_INNER_ITERATIONS }, out);
    add(ui, "Inner residuals below…", StopKind::InnerResiduals { below: fluidcraft::case::INNER_RESIDUAL_LIMIT }, out);
    ui.menu_button("Report converged (asymptotic)", |ui| {
        if case.reports.is_empty() {
            ui.weak("add a report first");
        }
        for r in case.reports.iter() {
            asymptotic_item(ui, case, &r.name, r.name.as_str(), out);
        }
    });
    // a report below or above a value, its standard deviation, its relative change
    for (menu, which) in [("Report below / above a value", "report_limit"), ("Report standard deviation", "standard_deviation"), ("Report relative change", "relative_change")] {
        ui.menu_button(menu, |ui| {
            if case.reports.is_empty() {
                ui.weak("add a report first");
            }
            for r in case.reports.iter() {
                if let Some(kind) = fluidcraft::case::report_criterion(which, &r.name, case.solver.method.run_kind(), PASS_TIME.with(|c| c.get())) {
                    edit(ui, &r.name, Edit::AddStop { criterion: StopCriterion::new(kind) }, out);
                }
            }
        });
    }
}

/// Stop when `report` settles, as FluidCraft suggests for the case's kind of run: over 100
/// iterations of a steady run, over half a flow-through of a run in time.
fn asymptotic_item(ui: &mut egui::Ui, case: &Case, text: &str, report: &str, out: &mut Vec<Command>) {
    let kind = fluidcraft::case::converged_default(report, case.solver.method.run_kind(), PASS_TIME.with(|c| c.get()));
    edit(ui, text, Edit::AddStop { criterion: StopCriterion::new(kind) }, out);
}

const PRESSURE_FORCE_HINT: &str = "Only the force the pressure puts on the surfaces, along the walls' normals (STAR-CCM+: force report, pressure; Fluent: pressure force). Finite-volume runs; the lattice solver gives the total only";
const SHEAR_FORCE_HINT: &str = "Only the force the flow's friction puts on the surfaces, along the walls (STAR-CCM+: force report, shear; Fluent: viscous force). Finite-volume runs; the lattice solver gives the total only";
const PROBE_SET_HINT: &str = "The value of a field at a point over the run. Any field of the solution, a derived field or a field function works, a point can follow a point probe part, and a probe set takes the points of a CSV file (STAR-CCM+: point probe parts, monitors; Fluent: point surfaces, surface monitors)";
const VOLUME_HINT: &str = "A statistic of a field over the cells of regions, solids and derived parts: volume or mass average, integral, extremes, the volume or mass itself (STAR-CCM+: volume average, volume integral, mass average reports; Fluent: volume integrals). Finite-volume runs";
const COP_HINT: &str = "The point on a plane where the moment of a force vanishes: where it acts, from the force and its moment (STAR-CCM+: centre of pressure report; Fluent: center of pressure in the force report)";
const SYSTEM_HINT: &str = "What the run reports about itself at every sample: its cell count, the time a step takes, the time elapsed, the memory it holds, the million cell updates per second. They plot like any report";

fn new_report_menu(ui: &mut egui::Ui, case: &Case, out: &mut Vec<Command>) {
    ui.menu_button("Force", |ui| {
        for (t, d, n) in [("Drag (x)", X, "Force x"), ("Side (y)", Y, "Force y"), ("Lift (z)", Z, "Force z")] {
            edit(ui, t, Edit::AddReport { report: Report::force(n, d) }, out);
        }
        // the finite-volume solvers split the force; the lattice gives the total only
        for part in [ForcePart::Pressure, ForcePart::Shear] {
            ui.menu_button(format!("{} force", part.label()), |ui| {
                for (t, d, n) in [("Drag (x)", X, "drag"), ("Side (y)", Y, "side force"), ("Lift (z)", Z, "lift")] {
                    let name = format!("{} {n}", part.label());
                    edit(ui, t, Edit::AddReport { report: Report { part, ..Report::force(&name, d) } }, out);
                }
            })
            .response
            .on_hover_text(if part == ForcePart::Pressure { PRESSURE_FORCE_HINT } else { SHEAR_FORCE_HINT });
        }
    });
    ui.menu_button("Force coefficient", |ui| {
        for (t, d, n) in
            [("Drag coefficient (x)", X, "Force coefficient x"), ("Side force coefficient (y)", Y, "Force coefficient y"), ("Lift coefficient (z)", Z, "Force coefficient z")]
        {
            edit(ui, t, Edit::AddReport { report: Report::coefficient(n, d) }, out);
        }
    });
    // about the origin of the part's coordinates; the report's panel moves the point
    ui.menu_button("Moment", |ui| {
        for (t, d, n) in [("About the X axis (roll)", X, "Moment X"), ("About the Y axis (pitch)", Y, "Moment Y"), ("About the Z axis (yaw)", Z, "Moment Z")] {
            edit(ui, t, Edit::AddReport { report: Report::moment(n, d, [0.0; 3]) }, out);
        }
    });
    // at the origin of the part's coordinates until the panel moves it
    ui.menu_button("Point probe", |ui| {
        for q in fluidcraft::case::ProbeQuantity::ALL {
            let kind = ReportKind::Probe { at: [0.0; 3], quantity: q, field: None, at_part: None, field_unit: String::new() };
            edit(ui, q.label(), Edit::AddReport { report: Report::new(&format!("Probe, {}", q.label().to_lowercase()), kind) }, out);
        }
        ui.separator();
        // any field of the solution; the panel picks which
        let kind = ReportKind::Probe { at: [0.0; 3], quantity: Default::default(), field: Some(fluidcraft_case::scene::FieldRef::new("Pressure")), at_part: None, field_unit: String::new() };
        edit(ui, "Any field…", Edit::AddReport { report: Report::new("Probe", kind) }, out);
        item(ui, "Probe set from file…", Command::ProbeSetFromFile, out);
    })
    .response
    .on_hover_text(PROBE_SET_HINT);
    ui.menu_button("Moment coefficient", |ui| {
        for (t, d, n) in [("About the X axis", X, "Moment coefficient X"), ("About the Y axis", Y, "Moment coefficient Y"), ("About the Z axis", Z, "Moment coefficient Z")] {
            edit(ui, t, Edit::AddReport { report: Report::moment_coefficient(n, d, [0.0; 3]) }, out);
        }
    });
    // from the part's geometry: a value at once, without a run
    ui.menu_button("Frontal area", |ui| {
        for (t, d, n) in [("Along X", X, "Frontal area X"), ("Along Y", Y, "Frontal area Y"), ("Along Z", Z, "Frontal area Z")] {
            edit(ui, t, Edit::AddReport { report: Report::frontal_area(n, d) }, out);
        }
    });
    // the flow Courant number of the cells at each step: a run in time of the finite-volume solver
    ui.menu_button("Courant number", |ui| {
        edit(ui, "Maximum Courant number", Edit::AddReport { report: Report::new("Maximum Courant number", ReportKind::CourantMax) }, out);
        edit(ui, "Mean Courant number", Edit::AddReport { report: Report::new("Mean Courant number", ReportKind::CourantMean) }, out);
    });
    // on boundaries and derived parts, from finite-volume runs; on the inlets until the panel
    // picks other parts
    ui.separator();
    ui.menu_button("Surface statistic", |ui| {
        use fluidcraft::reports::SurfaceStat as S;
        let inlets = case.pressure_drop_sides(&[], &[]).0;
        for (stat, field) in [
            (S::AreaAverage, "Pressure"),
            (S::MassFlowAverage, "Total pressure"),
            (S::MassFlow, "Pressure"),
            (S::VolumeFlow, "Pressure"),
            (S::Integral, "Pressure"),
            (S::Minimum, "Pressure"),
            (S::Maximum, "Pressure"),
            (S::StandardDeviation, "Velocity"),
            (S::UniformityIndex, "Velocity"),
            (S::Area, "Pressure"),
        ] {
            let name = if stat.uses_field() { format!("{} of {}", stat.label(), field.to_lowercase()) } else { stat.label().to_string() };
            let kind = ReportKind::Surface { statistic: stat, field: fluidcraft_case::scene::FieldRef::new(field), parts: inlets.clone(), field_unit: String::new() };
            edit(ui, stat.label(), Edit::AddReport { report: Report::new(&name, kind) }, out);
        }
    })
    .response
    .on_hover_text("A statistic of a field over boundaries and derived parts: averages, mass and volume flow, extremes, uniformity (STAR-CCM+: surface average, mass flow, uniformity reports; Fluent: surface integrals)");
    let drop = ReportKind::PressureDrop { from: vec![], to: vec![], pressure: Default::default(), weighting: Default::default() };
    edit(ui, "Pressure drop", Edit::AddReport { report: Report::new("Pressure drop", drop) }, out);
    // over the cells of regions and derived parts, from finite-volume runs; on the first region
    // until the panel picks other parts
    ui.menu_button("Volume", |ui| {
        use fluidcraft::reports::VolumeStat as V;
        let regions: Vec<String> = case.setup.regions.iter().map(|r| r.name.clone()).take(1).collect();
        for (stat, field) in [(V::VolumeAverage, "Velocity"), (V::MassAverage, "Velocity"), (V::VolumeIntegral, "Velocity"), (V::MassIntegral, "Velocity"), (V::Minimum, "Pressure"), (V::Maximum, "Pressure"), (V::Volume, "Pressure"), (V::Mass, "Pressure")] {
            let name = if stat.uses_field() { format!("{} of {}", stat.label(), field.to_lowercase()) } else { stat.label().to_string() };
            let kind = ReportKind::Volume { statistic: stat, field: fluidcraft_case::scene::FieldRef::new(field), parts: regions.clone(), field_unit: String::new() };
            edit(ui, stat.label(), Edit::AddReport { report: Report::new(&name, kind) }, out);
        }
        for s in case.setup.solids.iter().filter(|s| s.part_name().is_some()) {
            let report = Report::highest_temperature(&s.name);
            edit(ui, &report.name.clone(), Edit::AddReport { report }, out);
        }
    })
    .response
    .on_hover_text(VOLUME_HINT);
    // where the force acts, from the force and its moment
    ui.menu_button("Centre of pressure", |ui| {
        for (t, d, n, plane) in [("Of the drag (x), on a plane across X", X, "Drag centre", CopAxis::X), ("Of the side force (y), on a plane across Y", Y, "Side force centre", CopAxis::Y), ("Of the lift (z), on a plane across Z", Z, "Lift centre", CopAxis::Z)] {
            let kind = ReportKind::CentreOfPressure { direction: d, plane: CopPlane { axis: plane, value: 0.0 }, coordinate: None };
            edit(ui, t, Edit::AddReport { report: Report::new(n, kind) }, out);
        }
    })
    .response
    .on_hover_text(COP_HINT);
    // what the run reports about itself
    ui.menu_button("System", |ui| {
        for q in SystemQuantity::ALL {
            edit(ui, q.label(), Edit::AddReport { report: Report::new(q.label(), ReportKind::System { quantity: q }) }, out);
        }
    })
    .response
    .on_hover_text(SYSTEM_HINT);
    // of another report's values through the run
    ui.separator();
    ui.add_enabled_ui(!case.reports.is_empty(), |ui| {
        ui.menu_button("Statistic", |ui| {
            for r in case.reports.iter() {
                ui.menu_button(&r.name, |ui| statistic_menu(ui, &r.name, out));
            }
        })
        .response
        .on_hover_text(fluidcraft_api::nodeactions::STATISTIC_HINT)
        .on_disabled_hover_text("Add a report first: a statistic is taken of another report");
    });
    // worked out from the others and the parameters; the panel edits it
    let first = case.reports.iter().next().map_or("0".to_string(), |r| fluidcraft_case::params::reference(&r.name));
    let expression = ReportKind::Expression { expression: first, unit: String::new(), parameters: vec![] };
    edit(ui, "Expression", Edit::AddReport { report: Report::new("Expression", expression) }, out);
}

/// New statistic reports of `report`, over all samples until the panel picks another window.
fn statistic_menu(ui: &mut egui::Ui, report: &str, out: &mut Vec<Command>) {
    use fluidcraft::reports::{SampleStat, Window};
    for stat in SampleStat::ALL {
        let kind = ReportKind::Statistic { of: report.to_string(), statistic: stat, window: Window::All, unit: String::new() };
        edit(ui, stat.label(), Edit::AddReport { report: Report::new(&format!("{} of {report}", stat.label()), kind) }, out);
    }
}

fn new_plot_menu(ui: &mut egui::Ui, case: &Case, out: &mut Vec<Command>) {
    // a steady run's plots count iterations, other runs' the physical time
    let x_axis = XAxis::of_run(case.solver.method.run_kind());
    edit(ui, "Empty monitor plot", Edit::AddMonitor { monitor: Monitor { x_axis, ..Monitor::of("Monitor plot", &[]) } }, out);
    edit(ui, "Residual plot", Edit::AddMonitor { monitor: Monitor::residual_plot() }, out);
    let all: Vec<String> = case.reports.iter().map(|r| r.name.clone()).collect();
    ui.add_enabled_ui(!all.is_empty(), |ui| {
        edit(ui, "Plot of all reports", Edit::AddMonitor { monitor: Monitor { reports: all, x_axis, ..Monitor::of("All reports", &[]) } }, out)
    });
    ui.menu_button("Plot of one report", |ui| {
        for r in case.reports.iter() {
            plot_of(ui, case, &r.name, &r.name, out);
        }
    });
    // fields on parts: the speed along the first line probe until its panel picks others
    let line = case.derived_parts.iter().find(|d| matches!(d.shape, fluidcraft_case::scene::PartShape::Line { .. }));
    let parts: Vec<&str> = line.map(|d| d.name.as_str()).into_iter().collect();
    let xy = Monitor::xy("XY plot", &parts, fluidcraft::case::XyAxis::Distance, vec![fluidcraft_case::scene::FieldRef::new("Velocity")]);
    if ui.button("XY plot").on_hover_text(XY_HINT).clicked() {
        out.push(Command::Edit(Edit::AddMonitor { monitor: xy }));
    }
    let hist = Monitor::histogram("Histogram", fluidcraft::reports::Histogram::default());
    if ui.button("Histogram").on_hover_text(HISTOGRAM_HINT).clicked() {
        out.push(Command::Edit(Edit::AddMonitor { monitor: hist }));
    }
}

/// What New plot > Histogram makes.
const HISTOGRAM_HINT: &str = "How a field's values spread over the cells of regions and derived parts, or the faces of boundaries and surfaces, in bins: the wall y+ of a hull, the size of the cells \
                              (STAR-CCM+: histogram plot; Fluent: Histogram). Its panel picks the field, the parts, the bins and the weighting.";

/// What New plot > XY plot makes.
const XY_HINT: &str = "Fields on line probes, section planes and boundaries against the distance along a line or X, Y or Z, from the flow as it is or from \
                       saved steps of the run (STAR-CCM+: XY Plot; Fluent: Solution XY Plot). Its panel picks the parts and fields.";

fn plot_of(ui: &mut egui::Ui, case: &Case, text: &str, report: &str, out: &mut Vec<Command>) {
    let x_axis = XAxis::of_run(case.solver.method.run_kind());
    edit(ui, text, Edit::AddMonitor { monitor: Monitor { x_axis, ..Monitor::of(&format!("{report} monitor"), &[report]) } }, out);
}

fn new_scene_menu(ui: &mut egui::Ui, case: &Case, out: &mut Vec<Command>) {
    let add = |ui: &mut egui::Ui, text: &str, kind: SceneKind, out: &mut Vec<Command>| edit(ui, text, Edit::AddScene { scene: Scene::new(kind.default_name(), kind) }, out);
    // the scenes as STAR-CCM+ has them: pick the part and the field in the scene's panel
    let planned = fluidcraft_api::scenes::planned_fields(case);
    let fields: Vec<&str> = planned.iter().map(|(n, _, _)| *n).collect();
    for s in crate::scene_editor::Starter::ALL.into_iter().filter(|s| s.is_generic()) {
        let hint = match s {
            crate::scene_editor::Starter::ScalarScene => "A field as colours on a derived part or the walls: pick the part and the field in the panel",
            crate::scene_editor::Starter::MeshScene => "The cells (their edges) on a derived part or the walls: pick the parts in the panel. Needs saved fields from a run; to look at a mesh before a run use Mesh check.",
            crate::scene_editor::Starter::VectorScene => "Arrows of a vector field on a derived part or the walls",
            _ => "Streamlines seeded from a derived part, a line, a plane or a sphere",
        };
        if ui.button(s.label()).on_hover_text(hint).clicked() {
            out.push(Command::NewFieldScene(s));
            ui.close();
        }
    }
    ui.menu_button("Ready-made views", |ui| {
        for s in crate::scene_editor::Starter::ALL.into_iter().filter(|s| !s.is_generic() && s.offered(&fields)) {
            item(ui, s.label(), Command::NewFieldScene(s), out);
        }
    })
    .response
    .on_hover_text("Scenes that start with a section, isosurface or streamlines already placed around the part");
    add(ui, "Geometry", SceneKind::Geometry, out);
    add(ui, "Velocity, Z section", SceneKind::VelocityHorizontal, out);
    add(ui, "Velocity, Y section", SceneKind::VelocityVertical, out);
    ui.menu_button("Mesh check (before a run)", |ui| {
        for m in case.meshes.iter() {
            add(ui, &m.name, SceneKind::Mesh { mesh: m.name.clone(), also: vec![] }, out);
        }
        let names: Vec<String> = case.meshes.iter().map(|m| m.name.clone()).collect();
        if names.len() > 1 {
            ui.separator();
            add(ui, "All meshes together", SceneKind::Mesh { mesh: names[0].clone(), also: names[1..].to_vec() }, out);
        }
    });
}

/// The solver methods to switch between (see [`fluidcraft_api::nodeactions::solver_choices`]).
pub fn solver_choices(case: &Case) -> Vec<(String, SolverMethod)> {
    fluidcraft_api::nodeactions::solver_choices(case)
}

pub(crate) fn locked_note(ui: &mut egui::Ui, busy: bool) {
    if busy {
        ui.weak("Stop the run to change the set-up.");
        ui.separator();
    }
}

pub fn tree(ui: &mut egui::Ui, case: &Case, st: &mut TreeState) -> Vec<Command> {
    if st.pass.as_ref().and_then(|p| p.shown.as_ref()).is_some_and(|s| s.is_empty()) {
        ui.weak("Nothing in the tree matches the filter.");
        return vec![];
    }
    let mut cx = Cx { case, st, out: vec![] };
    let cx = &mut cx;

    if crate::setuptree::is_setup_case(case) {
        crate::setuptree::folders(ui, case, cx.st, &mut cx.out);
    } else {
        tunnel_folders(ui, case, cx);
    }
    // far-field noise, in either tree
    crate::setuptree::noise::folder_ui(ui, case, cx.st, &mut cx.out);

    folder(
        ui,
        cx,
        "meshes",
        "Meshes",
        true,
        |ui, cx| {
            for m in case.meshes.iter() {
                let node = NodeId::obj(Kind::Mesh, &m.name);
                if !cx.st.shows(&node) {
                    continue;
                }
                let used = case.solver.mesh == m.name;
                let mut t = RichText::new(if used { format!("{}  (solver)", m.name) } else { m.name.clone() });
                if !m.kind.fits(&case.solver.method) {
                    t = t.weak();
                }
                let badge = cx.st.meshes.get(&m.name).cloned().unwrap_or_default();
                let has_part = cx.st.has_part;
                let r = ui
                    .horizontal(|ui| {
                        let r = leaf(ui, node.clone(), t, cx.st, &mut cx.out);
                        mesh_badge(ui, &badge);
                        r
                    })
                    .inner;
                if let Some(r) = r {
                    let running = cx.st.busy;
                    let (st, o) = (state(cx.st), &mut cx.out);
                    r.on_hover_text(m.kind.describe()).context_menu(|ui| {
                        crate::nodeactions::menu(ui, case, &node, st, o, &mut |ui, slot, o| match slot {
                            Slot::Menu(_) => new_mesh_menu(ui, case, o),
                            // what is made of the mesh: generate, clear, show and export it
                            Slot::Extra => {
                                let from_file = matches!(m.kind, MeshKind::Polyhedral { source: PolySource::File { .. } });
                                mesh_actions(ui, m, !badge.making && (has_part || from_file), running, o);
                            }
                        });
                    });
                }
                if let Some(controls) = surface_controls_of(case, &m.name) {
                    surface_controls(ui, cx, &m.name, controls);
                }
                if let Some(zones) = zones_of(case, &m.name) {
                    refinement_zones(ui, cx, &m.name, zones);
                }
            }
        },
        new_menu(|ui, out| new_mesh_menu(ui, case, out)),
    );

    folder(
        ui,
        cx,
        "solvers",
        "Solvers",
        true,
        |ui, cx| {
            let mut t = RichText::new(solver_label(&case.solver.method));
            if !case.solver.method.runnable() {
                t = t.weak().italics();
            }
            if let Some(r) = leaf(ui, NodeId::Solver, t, cx.st, &mut cx.out) {
                let (st, o) = (state(cx.st), &mut cx.out);
                r.on_hover_text(case.solver.method.describe()).context_menu(|ui| crate::nodeactions::menu(ui, case, &NodeId::Solver, st, o, &mut crate::nodeactions::none));
            }
            // its children follow the models the run uses: time stepping and flow, the turbulence
            // with a RANS model, the energy with heat
            let parts = case.solver_parts();
            if !parts.is_empty() {
                ui.indent("solver parts", |ui| {
                    for p in parts {
                        let node = NodeId::SolverPart(p);
                        let Some(r) = leaf_with(ui, node.clone(), RichText::new(p.label()), Some(p.word()), cx.st, &mut cx.out) else { continue };
                        let (st, o) = (state(cx.st), &mut cx.out);
                        r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, st, o, &mut crate::nodeactions::none));
                    }
                });
            }
        },
        crate::nodeactions::none,
    );

    // stopping criteria, reports, plots and scenes can change while the case runs
    folder(
        ui,
        cx,
        "stopping",
        "Stopping criteria",
        true,
        |ui, cx| {
            let run = case.solver.method.run_kind();
            let met = MET.with(|m| m.borrow().clone());
            let entries = fluidcraft_api::groups::entries(case, "stopping");
            let (st0, out0) = (&mut *cx.st, &mut cx.out);
            crate::groupui::grouped(ui, case, st0, out0, "stopping", &entries, &|n| NodeId::obj(Kind::Stop, n), &mut |ui, st, out, name| {
                let Some(c) = case.stopping.by_name(name) else { return };
                // a criterion this kind of run does not check (a physical time on a steady run)
                let unused = c.kind.not_applicable(run);
                // ticked while the run meets it
                let met_now = c.enabled && unused.is_none() && met.contains(&c.name);
                let mut t = RichText::new(match (c.enabled, c.logic) {
                    (false, _) => format!("{}  (off)", c.name),
                    (true, _) if unused.is_some() => format!("{}  (not used)", c.name),
                    (true, Logic::And) => format!("{}  (and)", c.name),
                    _ => c.name.clone(),
                });
                if !c.enabled || unused.is_some() {
                    t = t.weak();
                }
                let node = NodeId::obj(Kind::Stop, &c.name);
                let drawn = if met_now && st.shows(&node) {
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 3.0;
                        let r = leaf(ui, node.clone(), t, st, out);
                        tick(ui);
                        r
                    })
                    .inner
                } else {
                    leaf(ui, node.clone(), t, st, out)
                };
                if let Some(r) = drawn {
                    let (sta, o) = (state(st), &mut *out);
                    let hover = match unused {
                        Some(why) => format!("{}. Not used: {why}", c.kind.describe()),
                        None if met_now => format!("{}. Met now.", c.kind.describe()),
                        None => c.kind.describe(),
                    };
                    r.on_hover_text(hover).context_menu(|ui| crate::nodeactions::menu(ui, case, &node, sta, o, &mut new_menu(|ui, o| new_stop_menu(ui, case, o))));
                }
            });
            if case.stopping.is_empty() {
                ui.weak("  (none: runs until you press Stop)");
            }
        },
        // Enable all and Disable all are the folder's own entries of the list
        new_menu(|ui, out| new_stop_menu(ui, case, out)),
    );

    let reports = folder_header(
        ui,
        cx,
        "reports",
        "Reports",
        true,
        |ui, cx| {
            let entries = fluidcraft_api::groups::entries(case, "reports");
            let (st0, out0) = (&mut *cx.st, &mut cx.out);
            crate::groupui::grouped(ui, case, st0, out0, "reports", &entries, &|n| NodeId::obj(Kind::Report, n), &mut |ui, st, out, name| {
                let Some(r) = case.reports.by_name(name) else { return };
                let node = NodeId::obj(Kind::Report, &r.name);
                // (one the filter hides takes no line)
                let value = VALUES.with(|c| c.borrow().get(&r.name).cloned()).filter(|_| st.shows(&node));
                let drawn = match value {
                    Some(v) => {
                        ui.horizontal(|ui| {
                            let resp = leaf(ui, node.clone(), RichText::new(&r.name), st, out);
                            // (its name being typed takes the room)
                            if resp.is_some() {
                                crate::answer::beside(ui, &v);
                            }
                            resp
                        })
                        .inner
                    }
                    None => leaf(ui, node.clone(), RichText::new(&r.name), st, out),
                };
                if let Some(resp) = drawn {
                    let (sta, o) = (state(st), &mut *out);
                    resp.context_menu(|ui| {
                        crate::nodeactions::menu(ui, case, &node, sta, o, &mut |ui, slot, out| match slot {
                            Slot::Menu(_) => new_report_menu(ui, case, out),
                            // its value now, in the output window
                            Slot::Extra => item(ui, "Show value", Command::ShowReportValue(r.name.clone()), out),
                        })
                    });
                }
            });
        },
        |ui, slot, out| match slot {
            Slot::Menu(_) => new_report_menu(ui, case, out),
            Slot::Extra => {
                item(ui, "Show values", Command::Open(NodeId::ReportValues), out);
                let r = ui.button("Create HTML report…").on_hover_text("One page with the results, every setting and where it came from, the plots and the scenes. Opens in your browser; print it for a PDF. (STAR-CCM+: report export)");
                if r.clicked() {
                    out.push(Command::CreateReport);
                    ui.close();
                }
            }
        },
    );
    // a double-click opens the Report values tab
    if reports.is_some_and(|r| r.double_clicked()) {
        cx.out.push(Command::Open(NodeId::ReportValues));
    }

    // the runs once there is one: a click opens their table
    let runs = RUNS.with(|c| c.get());
    if runs > 0 {
        let node = NodeId::Runs;
        if let Some(r) = leaf(ui, node.clone(), RichText::new(format!("Runs ({runs})")), cx.st, &mut cx.out) {
            if r.on_hover_text("What each run of the case answered, and what was changed from one to the next").clicked() {
                cx.out.push(Command::Open(node));
            }
        }
    }
    if let Some(study) = STUDY.with(|c| c.borrow().clone()) {
        let node = NodeId::Study;
        if let Some(r) = leaf(ui, node.clone(), RichText::new(study), cx.st, &mut cx.out) {
            if r.on_hover_text("The parameter study: what each of the values tried gave").clicked() {
                cx.out.push(Command::Open(node));
            }
        }
    }

    // plots, field functions, derived parts and tools stay out of the tree until used; the
    // "Add to the set-up" menu (setuptree::add_menu) makes them
    if case.monitors.iter().next().is_some() {
    folder(
        ui,
        cx,
        "plots",
        "Plots",
        true,
        |ui, cx| {
            let entries = fluidcraft_api::groups::entries(case, "plots");
            let (st0, out0) = (&mut *cx.st, &mut cx.out);
            crate::groupui::grouped(ui, case, st0, out0, "plots", &entries, &|n| NodeId::obj(Kind::Monitor, n), &mut |ui, st, out, name| {
                let Some(m) = case.monitors.by_name(name) else { return };
                let node = NodeId::obj(Kind::Monitor, &m.name);
                if let Some(r) = leaf(ui, node.clone(), RichText::new(&m.name), st, out) {
                    let (sta, o) = (state(st), &mut *out);
                    r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, sta, o, &mut new_menu(|ui, o| new_plot_menu(ui, case, o))));
                }
            });
        },
        new_menu(|ui, out| new_plot_menu(ui, case, out)),
    );
    }

    if !case.field_functions.is_empty() {
    folder(
        ui,
        cx,
        "field_functions",
        "Field functions",
        !case.field_functions.is_empty(),
        |ui, cx| {
            for f in case.field_functions.iter() {
                let node = NodeId::obj(Kind::FieldFunction, &f.name);
                if let Some(r) = leaf(ui, node.clone(), RichText::new(&f.name), cx.st, &mut cx.out) {
                    let (st, o) = (state(cx.st), &mut cx.out);
                    r.on_hover_text(&f.expression).context_menu(|ui| {
                        crate::nodeactions::menu(ui, case, &node, st, o, &mut |ui, slot, out| {
                            if let Slot::Extra = slot {
                                item(ui, "Open editor", Command::OpenFieldFunctions, out);
                                if ui.button("Copy expression").clicked() {
                                    ui.ctx().copy_text(f.expression.clone());
                                    ui.close();
                                }
                            }
                        })
                    });
                }
            }
            if case.field_functions.is_empty() {
                ui.weak("  right-click: fields made from others by an expression");
            }
        },
        |ui, slot, out| {
            if let Slot::Extra = slot {
                item(ui, "Open editor", Command::OpenFieldFunctions, out);
                item(ui, "Import field functions…", Command::ImportFieldFunctions, out);
                ui.add_enabled_ui(!case.field_functions.is_empty(), |ui| item(ui, "Export field functions…", Command::ExportFieldFunctions, out));
            }
        },
    );

    }
    if !case.derived_parts.is_empty() {
    folder(
        ui,
        cx,
        "derived_parts",
        "Derived parts",
        !case.derived_parts.is_empty(),
        |ui, cx| {
            let entries = fluidcraft_api::groups::entries(case, "derived_parts");
            let (st0, out0) = (&mut *cx.st, &mut cx.out);
            crate::groupui::grouped(ui, case, st0, out0, "derived_parts", &entries, &|n| NodeId::obj(Kind::DerivedPart, n), &mut |ui, st, out, name| {
                let Some(p) = case.derived_parts.by_name(name) else { return };
                let t = RichText::new(&p.name);
                let node = NodeId::obj(Kind::DerivedPart, &p.name);
                if let Some(r) = leaf(ui, node.clone(), t, st, out) {
                    let (sta, o) = (state(st), &mut *out);
                    r.on_hover_text(p.shape.label()).context_menu(|ui| crate::nodeactions::menu(ui, case, &node, sta, o, &mut new_menu(crate::derived_parts::new_menu)));
                }
            });
            if case.derived_parts.is_empty() {
                ui.weak("  right-click: planes, spheres, lines, probes, ... to show fields on");
            }
        },
        new_menu(crate::derived_parts::new_menu),
    );
    }

    folder(
        ui,
        cx,
        "scenes",
        "Scenes",
        true,
        |ui, cx| {
            let entries = fluidcraft_api::groups::entries(case, "scenes");
            let (st0, out0) = (&mut *cx.st, &mut cx.out);
            crate::groupui::grouped(ui, case, st0, out0, "scenes", &entries, &|n| NodeId::obj(Kind::Scene, n), &mut |ui, st, out, name| {
                let Some(s) = case.scenes.by_name(name) else { return };
                let node = NodeId::obj(Kind::Scene, &s.name);
                if let Some(r) = leaf(ui, node.clone(), RichText::new(&s.name), st, out) {
                    let (sta, o) = (state(st), &mut *out);
                    r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, sta, o, &mut new_menu(|ui, o| new_scene_menu(ui, case, o))));
                }
                if let SceneKind::Field(f) = &s.kind {
                    displayers(ui, case, st, out, &s.name, f);
                }
            });
            ui.weak("  double-click to open");
        },
        new_menu(|ui, out| new_scene_menu(ui, case, out)),
    );

    tools_folder(ui, case, cx);
    crate::setuptree::add_menu(ui, case, cx.st, &mut cx.out);
    std::mem::take(&mut cx.out)
}

/// Tools: the global parameters, named values that numbers of the case can follow (ƒx), and the
/// tables, values of fields on parts in rows.
fn tools_folder(ui: &mut egui::Ui, case: &Case, cx: &mut Cx) {
    if case.parameters.is_empty() && case.tables.is_empty() {
        return;
    }
    folder(
        ui,
        cx,
        "tools",
        "Tools",
        true,
        |ui, cx| {
            if !case.parameters.is_empty() {
            folder(
                ui,
                cx,
                "parameters",
                "Parameters",
                true,
                |ui, cx| {
                    let values = case.parameter_values();
                    for p in case.parameters.iter() {
                        let shown = match values.get(&p.name) {
                            Some(Ok(q)) => format!("{} = {}", p.name, fluidcraft_case::params::format(*q)),
                            _ => format!("{} = ?", p.name),
                        };
                        let node = NodeId::obj(Kind::Parameter, &p.name);
                        if let Some(r) = leaf_with(ui, node.clone(), RichText::new(shown), None, cx.st, &mut cx.out) {
                            let (st, o) = (state(cx.st), &mut cx.out);
                            let about = if p.description.is_empty() { p.expression.clone() } else { format!("{}\n{}", p.expression, p.description) };
                            r.on_hover_text(about).context_menu(|ui| crate::nodeactions::menu(ui, case, &node, st, o, &mut crate::nodeactions::none));
                        }
                    }
                    if case.parameters.is_empty() {
                        ui.weak("  right-click: New parameter, a value any number can follow (ƒx)");
                    }
                },
                crate::nodeactions::none,
            );
            }
            if !case.tables.is_empty() {
            folder(
                ui,
                cx,
                "tables",
                "Tables",
                true,
                |ui, cx| {
                    for t in case.tables.iter() {
                        let node = NodeId::obj(Kind::Table, &t.name);
                        if let Some(r) = leaf_with(ui, node.clone(), RichText::new(&t.name), None, cx.st, &mut cx.out) {
                            let (st, o) = (state(cx.st), &mut cx.out);
                            r.on_hover_text(format!("{}: {}", t.kind_label(), crate::tables::describe(t))).context_menu(|ui| crate::nodeactions::menu(ui, case, &node, st, o, &mut crate::nodeactions::none));
                        }
                    }
                    if case.tables.is_empty() {
                        ui.weak("  right-click: Import CSV (measurements to plot against results) or New extracted table");
                    }
                },
                crate::nodeactions::none,
            );
            }
        },
        crate::nodeactions::none,
    );
}

/// The wind tunnel's geometry, regions and physics: fixed nodes for what its template makes.
fn tunnel_folders(ui: &mut egui::Ui, case: &Case, cx: &mut Cx) {
    let busy = cx.st.busy;
    folder(
        ui,
        cx,
        "geometry",
        "Geometry",
        true,
        |ui, cx| {
            folder(
                ui,
                cx,
                "parts",
                "Parts",
                true,
                |ui, cx| {
                    if !case.tunnel.parts.is_empty() {
                        tunnel_part_leaves(ui, case, cx.st, &mut cx.out);
                    } else if cx.st.has_part {
                        // the name reports, boundaries and the 3D view use for its surfaces ("Part/Body"), and the
                        // file it comes from beside it
                        let own = fluidcraft_api::commands::stl_part_name_of(case);
                        let name = match case.tunnel.stl.file_name() {
                            Some(f) => format!("{own}  ({})", f.to_string_lossy()),
                            None => own.clone(),
                        };
                        if let Some(r) = leaf(ui, NodeId::Part, RichText::new(name), cx.st, &mut cx.out) {
                            let (st, o) = (state(cx.st), &mut cx.out);
                            r.context_menu(|ui| crate::nodeactions::menu(ui, case, &NodeId::Part, st, o, &mut |ui, slot, o| part_menus(ui, case, slot, o)));
                        }
                        part_surface_leaves(ui, case, cx.st, &mut cx.out, &NodeId::Part, &own);
                    } else if let Some(m) = crate::setuptree::mesh_without_a_part(case) {
                        ui.weak(format!("  (none needed: the case runs on the mesh \"{m}\")"));
                    } else {
                        ui.weak("  (none: press Import part, or right-click Parts to import or add one)");
                    }
                },
                |ui, slot, out| geometry_menu(ui, case, busy, slot, out),
            );
        },
        |ui, slot, out| geometry_menu(ui, case, busy, slot, out),
    );

    // its fluid, physics and region (with its boundaries) are the setup's, as in every case:
    // the same nodes, menus and panels
    crate::setuptree::setup_folders(ui, case, cx.st, &mut cx.out);
}

/// The menus a part's entries open: Add part and Couple to a structure (FSI).
pub(crate) fn part_menus(ui: &mut egui::Ui, case: &Case, slot: Slot, out: &mut Vec<Command>) {
    match slot {
        Slot::Menu(a) if a.command.as_deref() == Some("fsi.add") => crate::setuptree::new_fsi_menu(ui, &case.setup, out),
        Slot::Menu(_) => new_part_menu(ui, out),
        Slot::Extra => {}
    }
}

/// What the Geometry and Parts folders draw themselves: the parts to add, and an STL as the
/// case's one part (while it has no parts; not while a run goes).
pub(crate) fn geometry_menu(ui: &mut egui::Ui, case: &Case, busy: bool, slot: Slot, out: &mut Vec<Command>) {
    match slot {
        Slot::Menu(_) => new_part_menu(ui, out),
        Slot::Extra if case.tunnel.parts.is_empty() => {
            let r = ui
                .add_enabled(!busy, egui::Button::new("Import part…"))
                .on_hover_text("Read STL, 3MF or STEP files as the case's parts, a unit each")
                .on_disabled_hover_text(crate::nodeactions::LOCKED);
            if r.clicked() {
                out.push(Command::ImportStl);
                ui.close();
            }
        }
        Slot::Extra => {}
    }
}

/// The parts of a wind tunnel made of parts, each with its menu: in the wind tunnel's tree, and
/// in the setup tree of such a tunnel with objects of your own (a boundary on a part's surface).
pub(crate) fn tunnel_part_leaves(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>) {
    for p in &case.tunnel.parts {
        let node = NodeId::TunnelPart(p.name.clone());
        let word = part_word(&p.source);
        // a part read from a file says which file, as the case's one STL part does before it is cut up
        let label = match &p.source {
            PartSource::Discrete { file, .. } => file.file_name().map(|f| f.to_string_lossy().into_owned()),
            _ => None,
        };
        let label = format!("{}  ({})", p.name, label.as_deref().unwrap_or(word));
        if let Some(r) = leaf_with(ui, node.clone(), RichText::new(label), Some(word), st, out) {
            let s = state(st);
            r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, s, out, &mut |ui, slot, o| part_menus(ui, case, slot, o)));
        }
        part_surface_leaves(ui, case, st, out, &node, &p.name);
    }
}

/// The surfaces of part `part` (drawn under its node `owner`), each with the menu of its operations:
/// rename, split by angle, split apart, combine.
pub(crate) fn part_surface_leaves(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>, owner: &NodeId, part: &str) {
    let Some(names) = fluidcraft_api::nodeactions::part_surfaces(case, part) else { return };
    let path = format!("geometry/parts/{part}/surfaces");
    if !st.covers(&path) {
        return;
    }
    let reveal = st.reveal && matches!(st.selected, NodeId::PartSurface(p, _) if p == part);
    ui.indent(("surfaces of", part), |ui| {
        let header = st.header(egui::CollapsingHeader::new(format!("Surfaces ({})", names.len())).default_open(false), ("part surfaces", part));
        let r = header.open(reveal.then_some(true)).show(ui, |ui| {
            for n in &names {
                let node = NodeId::PartSurface(part.to_string(), n.clone());
                let Some(r) = leaf_with(ui, node.clone(), RichText::new(n), Some("Geometry surface"), st, out) else { continue };
                let s = state(st);
                r.context_menu(|ui| crate::nodeactions::menu(ui, case, &node, s, out, &mut crate::nodeactions::none));
            }
        });
        let id = r.header_response.id;
        st.header_drawn(&path, id);
        let open = egui::collapsing_header::CollapsingState::load(ui.ctx(), id).is_some_and(|s| s.is_open());
        st.folds(owner, &path, open);
        let h = match fluidcraft_api::glossary::lookup("Geometry surface") {
            Some(t) => r.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t)),
            None => r.header_response,
        };
        let s = state(st);
        h.context_menu(|ui| crate::nodeactions::folder_menu(ui, case, &path, s, out, &mut crate::nodeactions::none));
    });
}

/// What a part is made from, in a word for the tree.
pub fn part_word(s: &PartSource) -> &'static str {
    match s {
        PartSource::Parametric { .. } => "SolidCraft",
        PartSource::Discrete { file, .. } if file.extension().is_some_and(|e| e.eq_ignore_ascii_case("3mf")) => "3MF",
        PartSource::Discrete { file, .. } if fluidcraft::parts::is_step(file) => "STEP",
        PartSource::Discrete { .. } => "STL",
        PartSource::Box { .. } => "box",
        PartSource::Sphere { .. } => "sphere",
        PartSource::Cylinder { .. } => "cylinder",
        PartSource::Buildings { .. } => "buildings",
    }
}

/// The parts that can be added: a shape (a size to start from, set in its panel), an STL, 3MF
/// or STEP file, or a SolidCraft design. A case with one STL part keeps it as a part of its own.
pub(crate) fn new_part_menu(ui: &mut egui::Ui, out: &mut Vec<Command>) {
    let add = |source: serde_json::Value| Command::Exec("parts.add".into(), json!({ "source": source }));
    item(ui, "Box", add(json!({"type": "box", "size": [0.1, 0.1, 0.1]})), out);
    item(ui, "Sphere", add(json!({"type": "sphere", "radius": 0.05})), out);
    item(ui, "Cylinder", add(json!({"type": "cylinder", "radius": 0.05, "length": 0.2, "axis": "z"})), out);
    ui.separator();
    item(ui, "STL, 3MF or STEP file…", Command::PickPartFile { part: None, design: false }, out);
    item(ui, "SolidCraft design (.sc)…", Command::PickPartFile { part: None, design: true }, out);
}

/// The solver in plain words for the tree; the technical name is in the tooltip.
pub fn solver_label(m: &SolverMethod) -> &'static str {
    match m {
        SolverMethod::Lbm { .. } => "Flow solver (lattice Boltzmann)",
        SolverMethod::FvRans { .. } => "Flow solver (finite volume, RANS)",
        SolverMethod::FvDensity { .. } => "Flow solver (finite volume, compressible)",
    }
}

/// Short label for a report kind.
pub fn report_kind_label(k: &ReportKind) -> &'static str {
    match k {
        ReportKind::Force { .. } => "Force",
        ReportKind::ForceCoefficient { .. } => "Force coefficient",
        ReportKind::Moment { .. } => "Moment",
        ReportKind::MomentCoefficient { .. } => "Moment coefficient",
        ReportKind::Probe { .. } => "Point probe",
        ReportKind::FrontalArea { .. } => "Frontal area",
        ReportKind::CourantMax => "Maximum Courant number",
        ReportKind::CourantMean => "Mean Courant number",
        ReportKind::Surface { .. } => "Surface statistic",
        ReportKind::Volume { .. } => "Volume report",
        ReportKind::CentreOfPressure { .. } => "Centre of pressure",
        ReportKind::System { .. } => "System report",
        ReportKind::PressureDrop { .. } => "Pressure drop",
        ReportKind::Statistic { .. } => "Statistic",
        ReportKind::Expression { .. } => "Expression",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::{RansModel, TimeScheme};

    #[test]
    fn a_picture_or_plot_of_the_run_stays_in_front_when_a_new_run_starts() {
        let mut case = Case::default();
        case.scenes.0.push(fluidcraft::case::Scene::new("Streamlines", SceneKind::Field(Default::default())));
        let scene = |n: &str| NodeId::obj(Kind::Scene, n);
        for n in [
            scene("Streamlines"),
            scene("Velocity, Z section"),
            scene("Velocity, Y section"),
            NodeId::obj(Kind::Monitor, &case.monitors.get(0).unwrap().name),
            NodeId::ReportValues,
        ] {
            assert!(n.exists(&case) && n.shows_a_run(&case), "{n:?}");
        }
        // the geometry shows nothing of it, nor does a scene that is gone
        let geometry = case.scenes.iter().find(|s| s.kind == SceneKind::Geometry).unwrap();
        for n in [scene(&geometry.name), scene("Gone"), NodeId::Solver, NodeId::Part] {
            assert!(!n.shows_a_run(&case), "{n:?}");
        }
    }

    /// The text the tree paints for `case`, as it shows on the second frame (the first lays out).
    fn painted(case: &Case) -> Vec<String> {
        painted_with(case, &Default::default())
    }

    /// [`painted`], with these badges next to the meshes.
    fn painted_with(case: &Case, badges: &std::collections::HashMap<String, crate::meshstatus::Badge>) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let ctx = egui::Context::default();
        let issues = case.issues();
        let (selected, mut renaming) = (NodeId::Solver, None);
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 3000.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                let mut st = TreeState { selected: &selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy: false, reveal: false, issues: &issues, meshes: badges, pass: None };
                assert!(tree(ui, case, &mut st).is_empty(), "drawing asked for nothing");
            });
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        text
    }

    /// The texts painted after a right-click on the tree's text `at` (with a run going: `busy`).
    fn right_click(case: &Case, at: &str, busy: bool) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<(String, egui::Pos2)>) {
            match s {
                egui::Shape::Text(t) => out.push((t.galley.text().to_string(), t.pos + t.galley.size() / 2.0)),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let ctx = egui::Context::default();
        let issues = case.issues();
        let badges = Default::default();
        let (selected, mut renaming) = (NodeId::Solver, None);
        let (mut text, mut pos) = (vec![], None);
        for frame in 0..6 {
            let mut input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 3000.0))), time: Some(frame as f64 * 0.05), ..Default::default() };
            if let Some(p) = pos.filter(|_| (2..4).contains(&frame)) {
                let button = |pressed| egui::Event::PointerButton { pos: p, button: egui::PointerButton::Secondary, pressed, modifiers: Default::default() };
                input.events = if frame == 2 { vec![egui::Event::PointerMoved(p), button(true)] } else { vec![button(false)] };
            }
            let mut out = ctx.run_ui(input, |ui| {
                let mut st = TreeState { selected: &selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy, reveal: false, issues: &issues, meshes: &badges, pass: None };
                tree(ui, case, &mut st);
            });
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
            pos = pos.or_else(|| text.iter().find(|(t, _)| t == at).map(|(_, p)| *p));
        }
        text.into_iter().map(|(t, _)| t).collect()
    }

    /// A field scene's displayers are nodes of the tree: a path by index, which finds the node
    /// again, the search lists them, and the eye is `object.set` on the scene, undone with Ctrl+Z.
    #[test]
    fn a_field_scenes_displayers_are_nodes() {
        use fluidcraft_case::scene::{ColorBy, Displayer, FieldScene, Shape};
        let mut case = Case::default();
        let one = |n: &str| Displayer::new(n, Shape::Surfaces { names: vec![] }, ColorBy::default());
        let mut f = FieldScene::with(one("Walls"));
        f.displayers.push(one("Wake"));
        case.scenes.add(Scene::new("Flow", SceneKind::Field(f)));
        let node = NodeId::Displayer("Flow".into(), 1);
        assert_eq!(node.path(), "scenes/Flow/displayers/1");
        assert!(node.exists(&case));
        assert!(!NodeId::Displayer("Flow".into(), 2).exists(&case));
        assert!(!NodeId::Displayer("Nowhere".into(), 0).exists(&case));
        assert_eq!(crate::setuptree::node_of(&case, "scenes/Flow/displayers/1"), Some(node.clone()));
        assert_eq!(crate::setuptree::node_of(&case, "scenes/Flow/displayers/7"), None);
        assert_eq!(crate::treefilter::tree_path("scenes/Flow/displayers/1/opacity").as_deref(), Some("scenes/Flow/displayers/1"));
        assert!(crate::treefilter::tree_nodes(&case, false).iter().any(|f| f.node == node));
        assert_eq!(crate::treefilter::parent(&node), Some(NodeId::obj(Kind::Scene, "Flow")));
        // its menu: the eye hides it with object.set on the scene
        let list = crate::nodeactions::actions(&case, &node, Default::default());
        let eye = list.iter().find(|a| a.label == "Hide").expect("Hide");
        assert_eq!(eye.command.as_deref(), Some("object.set"));
        let p = eye.params.clone().unwrap();
        assert_eq!(p["object"]["displayers"][1]["visible"], false);
        assert_eq!(p["object"]["displayers"][0]["visible"], true);
        assert_eq!(p["name"], "Flow");
    }

    /// A right-click on a node or a folder of the tree opens the menu every node has (see
    /// [`crate::nodeactions`]): the same order, the keys, and what cannot be done greyed.
    #[test]
    fn a_right_click_opens_the_nodes_menu() {
        let case = Case::default();
        let t = right_click(&case, "Drag coefficient", false);
        let at = |x: &str| t.iter().rposition(|s| s == x).unwrap_or_else(|| panic!("{x} not in {t:?}"));
        for (a, b) in [("Edit", "New report"), ("New report", "Rename"), ("Rename", "F2"), ("Duplicate", "Copy"), ("Paste", "Paste values"), ("Paste values", "Delete"), ("Delete", "Stop when converged"), ("Stop when converged", "What is this?")] {
            assert!(at(a) < at(b), "{a} before {b}: {t:?}");
        }
        // a folder: New, Paste, its own items and What is this?
        let t = right_click(&case, "Reports", false);
        for x in ["New report", "Paste", "Create HTML report…", "What is this?"] {
            assert!(t.iter().any(|s| s == x), "{x} not in {t:?}");
        }
        // the Stopping criteria folder switches them all on or off, in the list's order
        let t = right_click(&case, "Stopping criteria", false);
        let at = |x: &str| t.iter().rposition(|s| s == x).unwrap_or_else(|| panic!("{x} not in {t:?}"));
        for (a, b) in [("New stopping criterion", "Paste"), ("Paste", "Enable all"), ("Enable all", "Disable all"), ("Disable all", "What is this?")] {
            assert!(at(a) < at(b), "{a} before {b}: {t:?}");
        }
        // while a run goes, the set-up is locked: the menu says so, and shows what it holds
        let t = right_click(&case, "Inlet  (inlet)", true);
        assert!(t.iter().any(|s| s == crate::nodeactions::LOCKED), "{t:?}");
        assert!(t.iter().any(|s| s == "Copy conditions to…"), "{t:?}");
    }

    /// An imported mesh has none of the wind tunnel's sides, so the tunnel's boundaries are "not
    /// used" while the solver runs on it, and its inlet is put aside. On a mesh of the tunnel it is
    /// the other way round.
    #[test]
    fn a_boundary_the_mesh_does_not_have_is_not_used() {
        let mut s = fluidcraft_api::Session::default();
        fluidcraft_api::execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 40, "radius_chords": 10})).unwrap();
        let has = |t: &[String], x: &str| t.iter().any(|s| s == x);
        let t = painted(&s.case);
        for x in ["inlet  (inlet)", "outlet  (outlet)", "wall_airfoil  (wall)", "Outlet  (not used)", "Tunnel sides  (not used)"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
        assert!(!t.iter().any(|x| x.starts_with("Inlet")), "{t:?}");
        fluidcraft_api::execute(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "cumulant", "gpu": false}})).unwrap();
        let t = painted(&s.case);
        for x in ["Inlet  (inlet)", "Outlet  (outlet)", "outlet  (not used)", "wall_airfoil  (not used)"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
        assert!(!t.iter().any(|x| x.starts_with("inlet")), "{t:?}");
    }

    /// A group is a sub-folder of its folder: drawn with its objects inside, before the objects of
    /// no group, with the menu of a folder; the objects' own paths stay as they are.
    #[test]
    fn a_group_is_a_sub_folder_with_a_menu_of_its_own() {
        let mut s = fluidcraft_api::Session::default();
        for n in ["Fx", "Fy"] {
            fluidcraft_api::execute(&mut s, "report.add", json!({"report": {"name": n, "type": "force", "direction": [1.0, 0.0, 0.0]}})).unwrap();
        }
        fluidcraft_api::execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fy"], "group": "Forces"})).unwrap();
        let t = painted(&s.case);
        let at = |x: &str| t.iter().position(|s| s == x).unwrap_or_else(|| panic!("{x} not in {t:?}"));
        // the group's folder comes before the objects that are in no group (Fx, and the default report)
        assert!(at("Forces") < at("Fy") && at("Fy") < at("Fx"), "{t:?}");
        let m = right_click(&s.case, "Forces", false);
        for x in ["New report", "Paste", "Rename group…", "Ungroup all", "What is this?"] {
            assert!(m.iter().any(|s| s == x), "{x} not in {m:?}");
        }
        // the object's menu moves it
        let m = right_click(&s.case, "Fx", false);
        assert!(m.iter().any(|s| s == "Move to group") && m.iter().any(|s| s == "Ungroup"), "{m:?}");
        // a boundary's group folder in the setup tree
        let region = s.case.setup.regions.get(0).unwrap().name.clone();
        let b = s.case.setup.regions.get(0).unwrap().boundaries.get(0).unwrap().name.clone();
        fluidcraft_api::execute(&mut s, "setup.group", json!({"region": region, "names": [b], "group": "Walls"})).unwrap();
        assert!(painted(&s.case).iter().any(|t| t == "Walls"));
        // the group is a node of the tree: a path, found by its name, and what it exists as
        let g = NodeId::Group("reports".into(), "Forces".into());
        assert_eq!(g.path(), "reports/group:Forces");
        assert!(g.exists(&s.case) && !NodeId::Group("reports".into(), "Nope".into()).exists(&s.case));
        assert_eq!(crate::setuptree::node_of(&s.case, "reports/group:Forces"), Some(g.clone()));
        assert_eq!(crate::setuptree::node_of(&s.case, &format!("regions/{region}/boundaries/group:Walls")), Some(NodeId::Group(format!("regions/{region}/boundaries"), "Walls".into())));
        assert_eq!(crate::setuptree::node_of(&s.case, "reports/group:Nope"), None);
        assert!(crate::treefilter::tree_nodes(&s.case, true).iter().any(|f| f.node == g));
        // an object is found by its group's name too
        let found = crate::treefilter::tree_nodes(&s.case, true);
        let fy = found.iter().find(|f| f.node == NodeId::obj(Kind::Report, "Fy")).unwrap();
        assert!(fy.shown.contains("forces"), "{}", fy.shown);
    }

    /// While the run meets a stopping criterion the tree ticks it: a tick painted after its name
    /// (the font has no ✓), which stays its name for the keys that go to a node by its letters.
    #[test]
    fn a_part_shows_its_surfaces_in_a_folder_under_it() {
        use fluidcraft::parts::{Part, PartSource};
        let mut case = Case::default();
        case.tunnel.parts = vec![Part {
            name: "Block".into(),
            source: PartSource::Box { size: [1.0, 1.0, 1.0] },
            placement: Default::default(),
            surface_ops: vec![],
            feature_angle: fluidcraft::parts::auto_feature_angle(),
        }];
        case.sync_setup();
        let t = painted(&case);
        assert!(t.iter().any(|s| s == "Surfaces (6)"), "{t:?}");
    }

    #[test]
    fn a_criterion_the_run_meets_is_ticked() {
        fn ticks(case: &Case) -> usize {
            fn walk(s: &egui::Shape, n: &mut usize) {
                match s {
                    egui::Shape::Path(p) if !p.closed && p.points.len() == 3 => *n += 1,
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, n)),
                    _ => {}
                }
            }
            let ctx = egui::Context::default();
            let (issues, badges) = (case.issues(), Default::default());
            let (selected, mut renaming) = (NodeId::Solver, None);
            let mut n = 0;
            for _ in 0..2 {
                let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 3000.0))), ..Default::default() };
                let mut out = ctx.run_ui(input, |ui| {
                    let mut st = TreeState { selected: &selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy: true, reveal: false, issues: &issues, meshes: &badges, pass: None };
                    tree(ui, case, &mut st);
                });
                n = 0;
                std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut n));
                out.drop_without_applying_deltas();
            }
            n
        }
        let case = Case::default();
        let run = case.solver.method.run_kind();
        let name = case.stopping.iter().find(|c| c.enabled && c.kind.not_applicable(run).is_none()).unwrap().name.clone();
        let before = ticks(&case);
        set_met(vec![name.clone()]);
        let (after, text) = (ticks(&case), painted(&case));
        set_met(vec![]);
        assert_eq!(after, before + 1);
        assert!(text.iter().any(|t| *t == name) && !text.iter().any(|t| t.contains('✓')), "{text:?}");
    }

    /// A mesh shows its cells after its name, grey before it is generated, and a painted ring
    /// (the font has no warning sign) when its generated mesh is out of date.
    #[test]
    fn a_mesh_shows_its_cells_and_when_it_is_out_of_date() {
        use crate::meshstatus::Badge;
        let case = Case::default();
        let lattice = case.meshes.get(0).unwrap().name.clone();
        let mut badges = std::collections::HashMap::new();
        badges.insert(lattice.clone(), Badge { cells: Some("about 2.1 M cells".into()), planned: true, ..Default::default() });
        let t = painted_with(&case, &badges);
        assert!(t.iter().any(|x| x == "· about 2.1 M cells"), "{t:?}");
        assert!(!t.iter().any(|x| x == "⚠"), "{t:?}");
        badges.insert(lattice, Badge { cells: Some("1.24 M cells".into()), stale: Some("Out of date: base size changed".into()), ..Default::default() });
        let t = painted_with(&case, &badges);
        assert!(t.iter().any(|x| x == "· 1.24 M cells") && !t.iter().any(|x| x == "⚠"), "{t:?}");
    }

    /// A report shows its value after its name once there is one.
    #[test]
    fn a_report_shows_its_value_after_its_name() {
        let case = Case::default();
        assert!(!painted(&case).iter().any(|t| t.contains("12.31 N")));
        let v = crate::answer::Value { text: "12.31 N".into(), tip: "From run 3 at iteration 300.".into(), unsettled: false };
        set_values([("Drag force".to_string(), v)].into());
        let t = painted(&case);
        set_values(Default::default());
        let name = t.iter().position(|x| x == "Drag force").expect("the report");
        assert_eq!(t[name + 1], "· 12.31 N", "{t:?}");
    }

    /// The wind tunnel's tree lists its boundaries as the setup has them, with their types:
    /// renamed, split, retyped.
    #[test]
    fn the_wind_tunnel_tree_lists_its_boundaries_as_they_are() {
        use fluidcraft_case::setup::{BoundaryKind, SetupEdit};
        let mut case = Case::default();
        let t = painted(&case);
        for b in ["Inlet  (inlet)", "Outlet  (outlet)", "Tunnel sides  (slip wall)", "Part surface  (wall)"] {
            assert!(t.iter().any(|x| x == b), "{b} not in {t:?}");
        }
        case.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        let roof = SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Tunnel sides +Z".into(), kind: Some(BoundaryKind::Outlet { pressure: 0.0 }), surfaces: None, damping: None };
        case.setup.apply(roof).unwrap();
        let t = painted(&case);
        assert!(t.iter().any(|x| x == "Tunnel sides \u{2212}Y  (slip wall)"), "{t:?}");
        assert!(t.iter().any(|x| x == "Tunnel sides +Z  (outlet)"), "{t:?}");
        assert!(!t.iter().any(|x| x == "Tunnel sides  (slip wall)"), "{t:?}");
    }

    /// The wind tunnel's tree has the setup's folders, as every case has: its material, its
    /// physics with the models it runs, and its region with the boundaries.
    #[test]
    fn the_wind_tunnel_tree_has_its_material_physics_and_region() {
        let has = |t: &[String], x: &str| t.iter().any(|s| s == x);
        let mut s = fluidcraft_api::Session::default();
        let t = painted(&s.case);
        for x in ["Materials", "Air", "Physics", "Fluid", "One fluid: Air", "Initial conditions: uniform velocity", "Regions", "Tunnel", "Boundaries", "Inlet  (inlet)"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
        // none of the fixed nodes it had, and one fluid has no waves
        for x in ["Wind tunnel", "Flow model", "Turbulence", "Initial conditions", "Waves: none (calm water)"] {
            assert!(!has(&t, x), "{x} in {t:?}");
        }
        // another material for its physics: still the wind tunnel's tree, with the new fluid
        fluidcraft_api::execute(&mut s, "physics.set", serde_json::json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}})).unwrap();
        assert!(!fluidcraft_api::setupedit::is_setup_case(&s.case.setup));
        let t = painted(&s.case);
        for x in ["Parts", "Water  (built-in)", "One fluid: Water", "Tunnel"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
    }

    #[test]
    fn switching_to_finite_volume_keeps_the_turbulence_model() {
        let mut case = Case::default();
        let from_lbm = solver_choices(&case);
        assert!(from_lbm.iter().all(|(t, _)| !t.contains("in development")), "{from_lbm:?}");
        assert_eq!(from_lbm[1].1, SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst });
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::SpalartAllmaras } }).unwrap();
        let from_fv = solver_choices(&case);
        assert_eq!(from_fv[2].1, SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::SpalartAllmaras });
        assert!(from_fv[2].0.contains("Spalart"), "{}", from_fv[2].0);
        // the physics the run reads has the same model
        let physics = case.setup.physics.get(0).unwrap();
        assert_eq!(physics.turbulence, fluidcraft_case::setup::Turbulence::SpalartAllmaras);
    }
}
