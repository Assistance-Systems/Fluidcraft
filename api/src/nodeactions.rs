// SPDX-License-Identifier: AGPL-3.0-or-later
//! What can be done with each node of the simulation tree, as one list in the order every menu
//! shows it: the default action (Open or Edit), New …, Rename, Duplicate, Copy, Paste, Delete,
//! what is special to that kind of node, and What is this?. Studio's tree menus, its search
//! (Ctrl+K) and its keys (Enter, F2, Ctrl+D, Ctrl+C, Ctrl+V, Del) all take this list, and the
//! read-only command `node.actions` gives it to agents, so they can never disagree.
//!
//! What a node cannot do stays in the list with the reason (`why_not`): a menu shows it greyed
//! with the reason on hover, and a key that asks for it shows the reason in the status bar.
//! Each action names the command that does it with its parameters, as an agent runs it; a few
//! are done by Studio itself (`studio`): typing the new name in the tree, opening a tab, a
//! window or a file dialog, or a menu of choices Studio builds (the New … menus).

use crate::Session;
use fluidcraft::case::{converged_default, report_criterion, Case, Kind, MeshKind, PolySource, RansModel, Report, ReportKind, SceneKind, SolverMethod, StopCriterion, TimeScheme, XAxis};
use fluidcraft::reports::{SampleStat, Window};
use fluidcraft_case::setup::{surface_label, Boundary, Launch, Phases, Setup, SetupKind};
use serde::Serialize;
use serde_json::{json, Value};

/// Where an action sits in the fixed order of every menu.
#[derive(Serialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Role {
    /// What Enter and a double-click do: Open (a plot, a scene) or Edit (show its properties).
    Default,
    /// New …: add an object of this kind.
    New,
    Rename,
    Duplicate,
    Copy,
    Paste,
    /// Paste values: the clipboard's settings onto this object (Ctrl+Shift+V).
    PasteValues,
    Delete,
    /// What is special to this kind of node.
    Kind,
    /// What is this?: the glossary's entry for what the node is.
    Help,
}

/// One entry of a node's menu.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub struct NodeAction {
    /// The menu's words.
    pub label: String,
    pub role: Role,
    /// Its key, as menus show it: F2, Ctrl+D, Del, …
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shortcut: Option<&'static str>,
    pub enabled: bool,
    /// Why it cannot be done now, when it cannot.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub why_not: Option<String>,
    /// The command that does it, as an agent runs it, with its parameters.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub command: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub params: Option<Value>,
    /// The parameter the caller adds: the new name of a rename, the clip of a paste, the region
    /// of a part's Assign to region….
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fill: Option<&'static str>,
    /// What Studio does itself: "edit" (show the properties), "open" (a tab), "rename" (type
    /// the new name in the tree), "menu" (a menu of choices it builds), "copy" and "paste" (the
    /// system clipboard), "explain" (the glossary), "import_stl", "render_in_blender",
    /// "show_in_scene" (run `command`, then open the scene it adds to), "study_part", "models" (a physics' Models window),
    /// "new_parameter", "check_mesh" (on a thread of its own), "export_mesh" (a save dialog
    /// for the `path` of `command`),
    /// and the dialogs "copy_conditions" (a boundary's Copy conditions to…) and "assign_parts"
    /// (Assign to region…), which run `command`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub studio: Option<&'static str>,
    /// What it does, in a sentence: the menu's hover text.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hint: Option<String>,
    /// For a choice that is on or off: a boundary's type, the reports a plot shows.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub checked: Option<bool>,
    /// The choices of a submenu.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub items: Vec<NodeAction>,
    /// The choices are switched on and off one by one (the reports a plot shows); else one of
    /// them is picked (a boundary's type), and the one `checked` is the current one.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub multiple: bool,
}

impl NodeAction {
    fn new(role: Role, label: impl Into<String>) -> NodeAction {
        NodeAction { label: label.into(), role, shortcut: None, enabled: true, why_not: None, command: None, params: None, fill: None, studio: None, hint: None, checked: None, items: vec![], multiple: false }
    }

    fn kind(label: impl Into<String>) -> NodeAction {
        NodeAction::new(Role::Kind, label)
    }

    fn run(mut self, id: &str, params: Value) -> NodeAction {
        self.command = Some(id.into());
        self.params = Some(params);
        self
    }

    fn studio(mut self, key: &'static str) -> NodeAction {
        self.studio = Some(key);
        self
    }

    fn key(mut self, k: &'static str) -> NodeAction {
        self.shortcut = Some(k);
        self
    }

    fn hint(mut self, h: impl Into<String>) -> NodeAction {
        self.hint = Some(h.into());
        self
    }

    fn fill(mut self, p: &'static str) -> NodeAction {
        self.fill = Some(p);
        self
    }

    fn checked(mut self, on: bool) -> NodeAction {
        self.checked = Some(on);
        self
    }

    fn items(mut self, v: Vec<NodeAction>) -> NodeAction {
        self.items = v;
        self
    }

    /// Greyed, with this reason, when there is one.
    fn unless(mut self, why: Option<String>) -> NodeAction {
        if let Some(w) = why {
            self.enabled = false;
            self.why_not = Some(w);
        }
        self
    }

    /// Greyed while a run goes: it changes the set-up.
    fn locked(self, busy: bool) -> NodeAction {
        self.unless(busy.then(|| LOCKED.to_string()))
    }
}

/// What a set-up change says while a run goes.
pub const LOCKED: &str = "Stop the run to change the set-up.";

/// What a statistic report is, on its menu entries.
pub const STATISTIC_HINT: &str = "A report of another report's mean, spread or extremes over a window of samples: all of them until its panel picks the last N samples or seconds, or from a step or a time on. It plots as a running value beside the report (STAR-CCM+: statistics report; Fluent: Average Over)";

/// What the list depends on besides the case.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    /// A run is going: the set-up (geometry, physics, meshes) is locked.
    pub busy: bool,
    /// The case's part is loaded.
    pub has_part: bool,
    /// Flow-through time of the run as set up (s), for the window of a new stopping criterion.
    pub pass_time: Option<f64>,
}

impl State {
    pub fn of(s: &Session) -> State {
        State { busy: s.running(), has_part: s.part.is_some(), pass_time: s.timing().map(|t| t.1) }
    }
}

/// The node's menu, in order; `None` when nothing is at `path`.
pub fn actions(case: &Case, path: &str, st: State) -> Option<Vec<NodeAction>> {
    let node = resolve(case, path)?;
    let path = path.trim_matches('/');
    let mut v = match &node {
        Node::Folder(_, new) => folder(case, path, new.as_ref(), st),
        Node::Group(folder, g) => group_folder(case, folder, g, st),
        Node::Obj(kind, name) => object(case, path, *kind, name, st),
        Node::Control(mesh, name) => control(mesh, name, st),
        Node::Displayer(scene, i) => displayer(case, scene, *i, st),
        Node::Zones(mesh) => vec![new_zone(mesh, Role::New, st), paste(None)],
        Node::Zone(mesh, name) => zone(case, mesh, name, st),
        Node::Solver => solver(case, st),
        Node::SolverPart(p) => solver_part(*p),
        Node::TunnelPart(p) => tunnel_part(case, path, p, st),
        Node::PartSurface(p, n) => part_surface(case, p, n, st),
        Node::Stl => stl(case, st),
        Node::Setup(kind, name, region) => setup_object(case, path, *kind, name, region.as_deref(), st),
        Node::BuiltIn(m) => built_in(&case.setup, path, m, st),
        Node::Inside { owner, delete, .. } => inside(owner, delete.clone(), st),
        Node::Mooring(b) => mooring(case, b, st),
        Node::Acoustics => acoustics(st),
        Node::Source(n) | Node::Receiver(n) => noise_object(matches!(node, Node::Source(_)), n, st),
    };
    // Paste values, next to Paste, for what takes a clip's settings
    if let (Some(at), true) = (v.iter().position(|a| a.role == Role::Paste), takes_values(&v, &node)) {
        v.insert(at + 1, paste_values(path));
    }
    // what it is, in the glossary's words
    v.push(help(&word_of(case, &node)));
    Some(v)
}

/// Whether a node takes pasted values: an object of the case's lists, a boundary, zone, body or frame,
/// which can be copied (what cannot has no clip of its kind either).
fn takes_values(menu: &[NodeAction], node: &Node) -> bool {
    matches!(node, Node::Obj(..) | Node::Setup(SetupKind::Boundary | SetupKind::Zone | SetupKind::Body | SetupKind::Frame, ..)) && find(menu, Role::Copy).is_some_and(|a| a.enabled)
}

/// Paste values: the settings of the object on the clipboard, but not its name, surfaces and other
/// references, onto this one.
fn paste_values(path: &str) -> NodeAction {
    NodeAction::new(Role::PasteValues, "Paste values")
        .key("Ctrl+Shift+V")
        .studio("paste_values")
        .run("clipboard.paste_values", json!({ "onto": [path] }))
        .fill("clip")
        .hint("Give it every setting of the object on the clipboard (copied from one of the same kind), but not its name, surfaces and other references (STAR-CCM+: copy properties)")
}

/// The action of `role` in `list`: what a key asks for.
pub fn find(list: &[NodeAction], role: Role) -> Option<&NodeAction> {
    list.iter().find(|a| a.role == role)
}

// ------------------------------------------------------------------------------ the nodes

/// What a tree path names.
#[derive(Clone, Debug, PartialEq)]
enum Node {
    /// A folder: its glossary word and what New adds there.
    Folder(&'static str, Option<New>),
    /// A group folder (`reports/group:Forces`): the tree folder it is in, its name.
    Group(String, String),
    Obj(Kind, String),
    /// A surface control of an automated mesh: mesh, control.
    Control(String, String),
    /// A displayer of a field scene: scene, index.
    Displayer(String, usize),
    /// The refinement zones of an automated mesh: mesh.
    Zones(String),
    /// A refinement zone of an automated mesh: mesh, zone.
    Zone(String, String),
    Solver,
    /// A child of the solver: its time stepping, flow, turbulence or energy numerics.
    SolverPart(fluidcraft_case::numerics::SolverPart),
    /// A part of a wind tunnel made of parts.
    TunnelPart(String),
    /// A surface of a part (Geometry > Parts > part > Surfaces): part, surface (without the part's name).
    PartSurface(String, String),
    /// The wind tunnel's one part, read from its STL file.
    Stl,
    /// An object `setup.rename` and `setup.delete` know: kind, name, region.
    Setup(SetupKind, String, Option<String>),
    /// A built-in material a physics uses.
    BuiltIn(String),
    /// What is part of another object (a physics model, a boundary's wave damping, a region's sea
    /// mesh plan, a body's launch): the owner ("the physics "Fluid""), its glossary word and what
    /// Delete does, when it does something.
    Inside { owner: String, what: &'static str, delete: Option<(String, Value, &'static str)> },
    /// A body's mooring lines.
    Mooring(String),
    Acoustics,
    Source(String),
    Receiver(String),
}

/// A folder's New: its label, and the command that adds (with its parameters when it adds
/// one thing straight away; else Studio's menu of choices); why it cannot add yet, when it
/// cannot.
#[derive(Clone, Debug, PartialEq)]
struct New {
    label: &'static str,
    command: &'static str,
    params: Option<Value>,
    why_not: Option<&'static str>,
}

fn new(label: &'static str, command: &'static str) -> Option<New> {
    Some(New { label, command, params: None, why_not: None })
}

fn new_with(label: &'static str, command: &'static str, params: Value) -> Option<New> {
    Some(New { label, command, params: Some(params), why_not: None })
}

/// A New that waits for something else first.
fn new_after(label: &'static str, command: &'static str, why_not: &'static str) -> Option<New> {
    Some(New { label, command, params: Some(json!({})), why_not: Some(why_not) })
}

/// The index of object `name` of `kind`.
fn index(case: &Case, kind: Kind, name: &str) -> Option<usize> {
    (0..case.len(kind)).find(|&i| case.name_of(kind, i) == Some(name))
}

fn resolve(case: &Case, path: &str) -> Option<Node> {
    let s = &case.setup;
    let path = path.trim_matches('/');
    let seg: Vec<&str> = path.split('/').collect();
    let own = |x: &str| x.to_string();
    let obj = |kind: Kind, name: &str| index(case, kind, name).map(|_| Node::Obj(kind, own(name)));
    // a group folder of a tree folder
    if let Some((folder, g)) = crate::groups::parse(path) {
        return crate::groups::groups(case, &folder).contains(&g).then_some(Node::Group(folder, g));
    }
    Some(match seg.as_slice() {
        ["meshes"] => Node::Folder("Mesh", new("New mesh", "mesh.add")),
        ["solvers"] => Node::Folder("Solver", None),
        ["stopping"] => Node::Folder("Stopping criteria", new("New stopping criterion", "stopping.add")),
        ["reports"] => Node::Folder("Report", new("New report", "report.add")),
        ["plots"] => Node::Folder("Plot", new("New plot", "monitor.add")),
        ["scenes"] => Node::Folder("Scene", new("New scene", "scene.add")),
        ["derived_parts"] => Node::Folder("Derived part", new("New derived part", "derived_part.add")),
        ["field_functions"] => Node::Folder("Field function", new_with("New field function", "field_function.add", new_field_function(case))),
        ["tables"] => Node::Folder("Table", new("Import CSV…", "table.import")),
        ["parameters" | "tools"] => Node::Folder("Parameter", new_with("New parameter", "parameter.add", new_parameter(case))),
        ["geometry"] if !case.tunnel.parts.is_empty() || !crate::setupedit::is_setup_case(s) => Node::Folder("Part", new("Add part", "parts.add")),
        ["geometry"] => Node::Folder("Part", None),
        ["materials"] => Node::Folder("Material", new_with("New material", "material.add", new_material())),
        ["physics"] => Node::Folder("Physics", new("New physics", "physics.add")),
        // STAR-CCM+: Regions > New; parts go into it with Assign to region…
        ["regions"] => Node::Folder("Region", new_with("New region", "region.add", json!({ "name": s.regions.unique_name("Region") }))),
        ["solids"] => Node::Folder("Solid", new("New solid", "solid.add")),
        ["bodies"] => Node::Folder("Body", new_with("New body", "body.add", json!({ "body": new_body(s) }))),
        ["panels"] => Node::Folder("Hull panels", new_panels(s)),
        ["frames"] => Node::Folder("Frame", new_frame()),
        ["fsi"] => Node::Folder("FSI", new("New FSI coupling", "fsi.add")),
        ["injectors"] => Node::Folder("Injector", new_injector()),
        ["acoustics"] if s.acoustics.is_none() => Node::Folder("Far-field noise", new("Switch on, placed round the part", "acoustics.around_part")),
        ["acoustics"] => Node::Acoustics,
        ["acoustics", "sources"] => Node::Folder("Source surface", new("New source surface", "acoustics.around_part")),
        ["acoustics", "receivers"] => Node::Folder("Receiver", new("New receiver", "acoustics.around_part")),
        ["acoustics", "sources", n] if s.acoustics.as_ref()?.sources.iter().any(|x| x.name == *n) => Node::Source(own(n)),
        ["acoustics", "receivers", n] if s.acoustics.as_ref()?.receivers.iter().any(|x| x.name == *n) => Node::Receiver(own(n)),
        ["solvers", "solver", part] if fluidcraft_case::numerics::SolverPart::from_id(part).is_some_and(|p| case.solver_parts().contains(&p)) => {
            Node::SolverPart(fluidcraft_case::numerics::SolverPart::from_id(part)?)
        }
        ["solvers" | "solver", ..] => Node::Solver,
        ["meshes", m, "controls"] if automated(case, m) => Node::Folder("Surface control", new_with("New surface control", "mesh.control.add", json!({ "mesh": m }))),
        ["meshes", m, "controls", c] if controls(case, m).is_some_and(|l| l.iter().any(|x| x.name == *c)) => Node::Control(own(m), own(c)),
        ["scenes", s, "displayers"] if field_scene(case, s).is_some() => Node::Folder("Displayer", None),
        ["scenes", s, "displayers", i] if i.parse::<usize>().is_ok_and(|i| field_scene(case, s).is_some_and(|f| i < f.displayers.len())) => Node::Displayer(own(s), i.parse().ok()?),
        ["meshes", m, "zones"] if automated(case, m) => Node::Zones(own(m)),
        ["meshes", m, "zones", z] if zones(case, m).is_some_and(|l| l.iter().any(|x| x.name == *z)) => Node::Zone(own(m), own(z)),
        ["meshes", m] => obj(Kind::Mesh, m)?,
        ["stopping", n] => obj(Kind::Stop, n)?,
        ["reports", n] => obj(Kind::Report, n)?,
        ["plots", n] => obj(Kind::Monitor, n)?,
        ["scenes", n] => obj(Kind::Scene, n)?,
        ["derived_parts", n] => obj(Kind::DerivedPart, n)?,
        ["field_functions", n] => obj(Kind::FieldFunction, n)?,
        ["parameters", n] => obj(Kind::Parameter, n)?,
        ["tables", n] => obj(Kind::Table, n)?,
        ["geometry", "parts", p] if case.tunnel.parts.iter().any(|x| x.name == *p) => Node::TunnelPart(own(p)),
        ["geometry", "parts", p, "surfaces"] if part_surfaces(case, p).is_some() => Node::Folder("Geometry surface", None),
        ["geometry", "parts", p, "surfaces", rest @ ..] if part_surfaces(case, p).is_some_and(|l| l.contains(&rest.join("/"))) => Node::PartSurface(own(p), rest.join("/")),
        // the wind tunnel's one part, before it is made of parts
        ["geometry", _] if !crate::setupedit::is_setup_case(s) && case.tunnel.parts.is_empty() => Node::Stl,
        ["geometry", p] if s.parts.find(p).is_some() && case.tunnel.parts.is_empty() => Node::Setup(SetupKind::Part, own(p), None),
        ["materials", m] if s.materials.find(m).is_some() => Node::Setup(SetupKind::Material, own(m), None),
        ["materials", m] if used_built_in(s, m) => Node::BuiltIn(own(m)),
        ["physics", c] if s.physics.find(c).is_some() => Node::Setup(SetupKind::Physics, own(c), None),
        ["physics", c, m] if s.physics.find(c).is_some() => {
            let what = model_label(m)?;
            Node::Inside { owner: format!("the physics \"{c}\""), what, delete: None }
        }
        ["regions", r] if s.regions.find(r).is_some() => Node::Setup(SetupKind::Region, own(r), None),
        ["regions", r, b] if boundary(s, r, b).is_some() => Node::Setup(SetupKind::Boundary, own(b), Some(own(r))),
        ["regions", r, "boundaries"] if s.regions.find(r).is_some() => Node::Folder("Boundary", new("New boundary", "boundary.add")),
        ["regions", r, "zones"] if s.regions.find(r).is_some() => Node::Folder("Physics zone", new("New zone", "zone.add")),
        ["regions", r, "joins"] if s.regions.find(r).is_some() => Node::Folder("Periodic pair", new("New periodic pair or interface", "periodic.add")),
        ["regions", r, "sea_mesh"] if s.regions.by_name(r)?.sea_mesh.is_some() => Node::Inside { owner: format!("the region \"{r}\""), what: "Sea mesh plan", delete: None },
        ["regions", r, "zones", z] if s.regions.by_name(r)?.zones.find(z).is_some() => Node::Setup(SetupKind::Zone, own(z), Some(own(r))),
        ["regions", r, "periodic", x] if s.regions.by_name(r)?.periodic.find(x).is_some() => Node::Setup(SetupKind::Periodic, own(x), Some(own(r))),
        ["regions", r, "interfaces", x] if s.regions.by_name(r)?.interfaces.find(x).is_some() => Node::Setup(SetupKind::Interface, own(x), Some(own(r))),
        ["regions", r, b, "damping"] if boundary(s, r, b)?.damping.is_some() => {
            let off = json!({"region": r, "name": b, "damping": false});
            Node::Inside { owner: format!("the boundary \"{b}\""), what: "Wave damping", delete: Some(("boundary.set".into(), off, "Remove the wave damping")) }
        }
        ["bodies", b] if s.bodies.find(b).is_some() => Node::Setup(SetupKind::Body, own(b), None),
        ["bodies", b, "launch"] if s.bodies.by_name(b)?.launch.is_some() => {
            let mut j = serde_json::to_value(s.bodies.by_name(b)?).ok()?;
            j.as_object_mut()?.remove("launch");
            Node::Inside { owner: format!("the body \"{b}\""), what: "Launch", delete: Some(("body.set".into(), json!({ "body": j }), "Remove the launch")) }
        }
        ["bodies", b, "mooring"] if !s.bodies.by_name(b)?.mooring.is_empty() => Node::Mooring(own(b)),
        ["panels", x] if s.panels.find(x).is_some() => Node::Setup(SetupKind::Panels, own(x), None),
        ["frames", x] if s.frames.find(x).is_some() => Node::Setup(SetupKind::Frame, own(x), None),
        ["solids", x] if s.solids.find(x).is_some() => Node::Setup(SetupKind::Solid, own(x), None),
        ["fsi", x] if s.fsi.find(x).is_some() => Node::Setup(SetupKind::Fsi, own(x), None),
        ["injectors", x] if s.injectors.find(x).is_some() => Node::Setup(SetupKind::Injector, own(x), None),
        _ => return None,
    })
}

/// The surface controls of automated mesh `mesh`.
fn controls<'a>(case: &'a Case, mesh: &str) -> Option<&'a [fluidcraft::case::SurfaceControl]> {
    match &case.meshes.by_name(mesh)?.kind {
        MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { controls, .. } } if !case.meshes_from_sea_plan() => Some(&controls.surfaces),
        _ => None,
    }
}

/// The field scene `name`.
fn field_scene<'a>(case: &'a Case, name: &str) -> Option<&'a fluidcraft_case::scene::FieldScene> {
    match &case.scenes.by_name(name)?.kind {
        fluidcraft::case::SceneKind::Field(f) => Some(f),
        _ => None,
    }
}

fn automated(case: &Case, mesh: &str) -> bool {
    controls(case, mesh).is_some()
}

/// The refinement zones of automated mesh `mesh`.
fn zones<'a>(case: &'a Case, mesh: &str) -> Option<&'a [fluidcraft::case::MeshZone]> {
    match &case.meshes.by_name(mesh)?.kind {
        MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } if !case.meshes_from_sea_plan() => Some(zones),
        _ => None,
    }
}

/// Boundary `b` of region `r`.
fn boundary<'a>(s: &'a Setup, r: &str, b: &str) -> Option<&'a Boundary> {
    s.regions.by_name(r)?.boundaries.by_name(b)
}

/// A built-in material a physics of the setup uses (the tree lists those with the case's own).
fn used_built_in(s: &Setup, m: &str) -> bool {
    let used = s.physics.iter().any(|c| match &c.phases {
        Phases::Single { material, .. } => material == m,
        Phases::FreeSurface { liquid, gas, .. } => liquid == m || gas == m,
    });
    used && fluidcraft_case::setup::material(m).is_some()
}

/// The models of a physics, by the last segment of their tree path, with their tree label.
pub const MODELS: [(&str, &str); 16] = [
    ("phases", "Phases"),
    ("time", "Time model"),
    ("turbulence", "Turbulence"),
    ("gravity", "Gravity"),
    ("energy", "Heat and scalars"),
    ("species", "Gases and density"),
    ("density", "Gases and density"),
    ("mixture", "Dispersed phase"),
    ("eulerian", "Eulerian multiphase"),
    ("fires", "Fires"),
    ("initial", "Initial conditions"),
    ("waves", "Waves"),
    ("particles", "Particles"),
    ("cavitation", "Cavitation"),
    ("multiphase", "More fluids"),
    ("ventilation", "Ventilation and comfort"),
];

/// A physics model's label, from its key.
pub fn model_label(key: &str) -> Option<&'static str> {
    MODELS.iter().find(|(k, _)| *k == key).map(|(_, l)| *l)
}

/// The glossary word for what the node at tree `path` is ("Report", "Boundary", "Physics zone").
pub fn node_word(case: &Case, path: &str) -> Option<String> {
    resolve(case, path).map(|n| word_of(case, &n))
}

/// The glossary word for what the node is.
fn word_of(case: &Case, n: &Node) -> String {
    let s = &case.setup;
    match n {
        Node::Folder(w, _) => (*w).into(),
        Node::Group(..) => "Group".into(),
        Node::Obj(k, _) => kind_word(*k).into(),
        Node::Control(..) => "Surface control".into(),
        Node::Displayer(..) => "Displayer".into(),
        Node::Zones(_) | Node::Zone(..) => "Refinement zone".into(),
        Node::Solver => "Solver".into(),
        Node::SolverPart(p) => p.word().into(),
        Node::TunnelPart(_) | Node::Stl => "Part".into(),
        Node::PartSurface(..) => "Geometry surface".into(),
        Node::Setup(SetupKind::Boundary, b, Some(r)) => boundary(s, r, b).map_or("Boundary", |b| boundary_type(b).word).into(),
        Node::Setup(k, ..) => setup_word(*k).into(),
        Node::BuiltIn(_) => "Material".into(),
        Node::Inside { what, .. } => (*what).into(),
        Node::Mooring(_) => "Mooring line".into(),
        Node::Acoustics => "Far-field noise".into(),
        Node::Source(_) => "Source surface".into(),
        Node::Receiver(_) => "Receiver".into(),
    }
}

/// The glossary word for a kind of object of the case.
pub fn kind_word(k: Kind) -> &'static str {
    match k {
        Kind::Mesh => "Mesh",
        Kind::Stop => "Stopping criteria",
        Kind::Report => "Report",
        Kind::Monitor => "Plot",
        Kind::Scene => "Scene",
        Kind::FieldFunction => "Field function",
        Kind::DerivedPart => "Derived part",
        Kind::Parameter => "Parameter",
        Kind::Table => "Table",
    }
}

fn setup_word(k: SetupKind) -> &'static str {
    match k {
        SetupKind::Material => "Material",
        SetupKind::Part => "Part",
        SetupKind::Physics => "Physics",
        SetupKind::Region => "Region",
        SetupKind::Boundary => "Boundary",
        SetupKind::Body => "Body",
        SetupKind::Panels => "Hull panels",
        SetupKind::Frame => "Frame",
        SetupKind::Zone => "Physics zone",
        SetupKind::Periodic => "Periodic pair",
        SetupKind::Interface => "Mesh interface",
        SetupKind::Solid => "Solid",
        SetupKind::Fsi => "FSI coupling",
        SetupKind::Injector => "Injector",
    }
}

// ------------------------------------------------------------------- the standard entries

fn edit() -> NodeAction {
    NodeAction::new(Role::Default, "Edit").key("Enter").studio("edit").hint("Show its properties")
}

fn open() -> NodeAction {
    NodeAction::new(Role::Default, "Open").key("Enter").studio("open").hint("Open it as a tab")
}

/// A New entry: one thing added straight away, or Studio's menu of choices.
fn new_entry(n: &New, busy: bool) -> NodeAction {
    let a = NodeAction::new(Role::New, n.label);
    let a = match &n.params {
        // a new parameter is named at once, in the tree
        Some(p) if n.command == "parameter.add" => {
            a.run(n.command, p.clone()).studio("new_parameter").hint("A named value, with a unit, that any number of the case can follow (ƒx)")
        }
        Some(p) => a.run(n.command, p.clone()),
        // a file picker of Studio's; an agent gives the path to the command itself
        None if n.command == "table.import" => NodeAction { command: Some(n.command.into()), ..a.studio("import_table").hint("Read a CSV file of measurements as a table, to plot against results") },
        // the choices are Studio's menu; an agent gives the object to the command itself
        None => NodeAction { command: Some(n.command.into()), ..a.studio("menu") },
    };
    a.locked(busy && !live(n.command)).unless(n.why_not.map(str::to_string))
}

/// Commands a running case takes at once (stopping criteria, reports, plots, scenes, derived
/// parts, field functions, tables): the rest change the set-up, which a run locks.
fn live(command: &str) -> bool {
    matches!(command.split('.').next(), Some("stopping" | "report" | "monitor" | "scene" | "derived_part" | "field_function" | "table"))
}

fn rename(id: &str, params: Value, fill: &'static str) -> NodeAction {
    NodeAction::new(Role::Rename, "Rename").key("F2").studio("rename").run(id, params).fill(fill).hint("Type a new name in the tree")
}

fn no(role: Role, label: &str, key: &'static str, why: impl Into<String>) -> NodeAction {
    NodeAction::new(role, label).key(key).unless(Some(why.into()))
}

fn no_rename(why: impl Into<String>) -> NodeAction {
    no(Role::Rename, "Rename", "F2", why)
}

fn duplicate(id: &str, params: Value) -> NodeAction {
    NodeAction::new(Role::Duplicate, "Duplicate").key("Ctrl+D").run(id, params).hint("A copy next to it, named … copy")
}

fn no_duplicate(why: impl Into<String>) -> NodeAction {
    no(Role::Duplicate, "Duplicate", "Ctrl+D", why)
}

fn copy(path: &str) -> NodeAction {
    NodeAction::new(Role::Copy, "Copy")
        .key("Ctrl+C")
        .studio("copy")
        .run("clipboard.copy", json!({ "paths": [path] }))
        .hint("Put it on the clipboard, to paste in this case, another case or a text")
}

fn no_copy(why: impl Into<String>) -> NodeAction {
    no(Role::Copy, "Copy", "Ctrl+C", why)
}

/// Paste: what is on the clipboard goes into its own folders; boundaries and zones into
/// `region`.
fn paste(region: Option<&str>) -> NodeAction {
    let p = region.map_or_else(|| json!({}), |r| json!({ "region": r }));
    NodeAction::new(Role::Paste, "Paste").key("Ctrl+V").studio("paste").run("clipboard.paste", p).fill("clip").hint("Add the objects on the clipboard, each in its own folder")
}

fn delete(id: &str, params: Value) -> NodeAction {
    NodeAction::new(Role::Delete, "Delete").key("Del").run(id, params).hint("Ctrl+Z brings it back")
}

fn no_delete(why: impl Into<String>) -> NodeAction {
    no(Role::Delete, "Delete", "Del", why)
}

fn help(word: &str) -> NodeAction {
    NodeAction::new(Role::Help, "What is this?").key("F1").studio("explain").run("help.glossary", json!({ "term": word })).hint("The glossary on what this is, with the STAR-CCM+ and Fluent names")
}

fn id_with(base: &Value, key: &str, v: Value) -> Value {
    let mut b = base.clone();
    b[key] = v;
    b
}

/// Move to group (the groups of its folder, and a new one named in Studio's dialog) and Ungroup
/// of an object in tree folder `folder`; `base` holds the command's parameters but the group.
fn group_items(case: &Case, folder: &str, command: &str, base: Value, name: &str, busy: bool) -> [NodeAction; 2] {
    let now = crate::groups::group_of(case, folder, name);
    let mut items: Vec<NodeAction> = crate::groups::groups(case, folder)
        .into_iter()
        .map(|g| {
            let mut p = base.clone();
            p["group"] = json!(g);
            NodeAction::kind(g.clone()).run(command, p).checked(now.as_deref() == Some(g.as_str()))
        })
        .collect();
    let mut p = base.clone();
    p["group"] = json!(crate::groups::unique_name(case, folder, "Group"));
    items.push(NodeAction::kind("New group…").run(command, p).studio("group_name").fill("group").hint("Name a new group: a sub-folder of this folder"));
    let mv = NodeAction::kind("Move to group").items(items).hint("Put it in a sub-folder of its folder. A group only organises the tree: names and runs stay as they are (STAR-CCM+: Group)").locked(busy);
    let un = NodeAction::kind("Ungroup")
        .run(command, base)
        .hint("Take it out of its group, directly in the folder again (STAR-CCM+: UnGroup)")
        .locked(busy)
        .unless(now.is_none().then(|| "It is not in a group".to_string()));
    [mv, un]
}

/// A group folder: New (what its folder adds), Paste, Rename group and Ungroup all.
fn group_folder(case: &Case, folder: &str, g: &str, st: State) -> Vec<NodeAction> {
    let mut v: Vec<NodeAction> = vec![];
    let setup = crate::groups::region_of(folder).is_some();
    if let Some(Node::Folder(_, Some(n))) = resolve(case, folder) {
        v.push(new_entry(&n, st.busy));
    }
    v.push(paste(crate::groups::region_of(folder)));
    let names = crate::groups::members(case, folder, g);
    let (command, base) = match (crate::groups::kind_of(folder), crate::groups::region_of(folder)) {
        (Some(k), _) => ("object.group", json!({"kind": k, "names": names})),
        (None, Some(r)) => ("setup.group", json!({"region": r, "names": names})),
        _ => return v,
    };
    let busy = st.busy && setup;
    let mut rn = base.clone();
    rn["group"] = json!(g);
    v.push(NodeAction::kind("Rename group…").run(command, rn).studio("group_name").fill("group").hint("Give the group another name").locked(busy));
    v.push(NodeAction::kind("Ungroup all").run(command, base).hint("Take every object out of the group, directly in the folder again: the group folder goes (STAR-CCM+: UnGroup)").locked(busy));
    v
}

/// Move earlier and Move later in its list.
fn moves(case: &Case, kind: Kind, name: &str, busy: bool) -> [NodeAction; 2] {
    let i = index(case, kind, name).unwrap_or(0);
    let n = case.len(kind);
    let mv = |label: &str, by: isize, why: Option<&str>| {
        NodeAction::kind(label).run("object.move", json!({"kind": kind, "name": name, "by": by})).locked(busy).unless(why.map(str::to_string))
    };
    [mv("Move earlier", -1, (i == 0).then_some("It is the first in its list")), mv("Move later", 1, (i + 1 >= n).then_some("It is the last in its list"))]
}

/// Move earlier and Move later of a setup object in its list (`setup.move`).
fn setup_moves(s: &Setup, kind: SetupKind, name: &str, region: Option<&str>, id: &Value, busy: bool) -> Vec<NodeAction> {
    fn at<T: fluidcraft_case::objects::Named + Clone>(l: &fluidcraft_case::objects::ObjectList<T>, name: &str) -> Option<(usize, usize)> {
        Some((l.find(name)?, l.len()))
    }
    let reg = || region.and_then(|r| s.regions.by_name(r));
    let pos = match kind {
        SetupKind::Material => at(&s.materials, name),
        SetupKind::Part => at(&s.parts, name),
        SetupKind::Physics => at(&s.physics, name),
        SetupKind::Region => at(&s.regions, name),
        SetupKind::Boundary => reg().and_then(|r| at(&r.boundaries, name)),
        SetupKind::Zone => reg().and_then(|r| at(&r.zones, name)),
        SetupKind::Periodic => reg().and_then(|r| at(&r.periodic, name)),
        SetupKind::Interface => reg().and_then(|r| at(&r.interfaces, name)),
        SetupKind::Body => at(&s.bodies, name),
        SetupKind::Panels => at(&s.panels, name),
        SetupKind::Frame => at(&s.frames, name),
        SetupKind::Solid => at(&s.solids, name),
        SetupKind::Fsi => at(&s.fsi, name),
        SetupKind::Injector => at(&s.injectors, name),
    };
    // a built-in material is not in the case's list until it is copied
    let Some((i, n)) = pos else { return vec![] };
    let mv = |label: &str, by: isize, why: Option<&str>| {
        let mut p = id.clone();
        p["by"] = json!(by);
        NodeAction::kind(label).run("setup.move", p).locked(busy).unless(why.map(str::to_string))
    };
    vec![mv("Move earlier", -1, (i == 0).then_some("It is the first in its list")), mv("Move later", 1, (i + 1 >= n).then_some("It is the last in its list"))]
}

// ------------------------------------------------------------------------- the node kinds

fn folder(case: &Case, path: &str, new: Option<&New>, st: State) -> Vec<NodeAction> {
    let mut v: Vec<NodeAction> = new.map(|n| new_entry(n, st.busy)).into_iter().collect();
    // boundaries and zones go into the region whose folder this is
    let region = path.strip_prefix("regions/").and_then(|r| r.split('/').next()).filter(|r| case.setup.regions.find(r).is_some());
    if path == "frames" {
        // a second New: the frame's kind is what each one says
        if let Some(n) = new_cylindrical_frame() {
            v.insert(1.min(v.len()), new_entry(&n, st.busy));
        }
    }
    if path == "tables" {
        // a second New: a table read from the solution instead of a file
        v.insert(1.min(v.len()), new_entry(&new_extracted_table(case), st.busy));
    }
    v.push(paste(region));
    if path == "stopping" {
        v.extend(enable_all(case));
    }
    if matches!(path, "regions" | "geometry") {
        v.push(assign_parts(&case.setup, None, st.busy));
    }
    if path == "materials" {
        v.push(add_from_library(st.busy));
    }
    // its objects in one table (Studio: a tab; agents: folder.table)
    if crate::foldertable::has_table(case, path) {
        let t = NodeAction::kind("Show as table").studio("table").hint("Its objects in one table: their main settings side by side, to compare, sort and set; Copy as CSV for a spreadsheet");
        v.push(NodeAction { command: Some("folder.table".into()), params: Some(json!({ "path": path })), ..t });
    }
    v
}

/// Add from library…: Studio's dialog with a search box lists the material library (the
/// compiled-in fluids, the built-in materials and the user's own), and adds the one picked
/// (`material.library.add`; the parameters are an example for agents, who give any name from
/// `material.library.list`).
fn add_from_library(busy: bool) -> NodeAction {
    NodeAction::kind("Add from library…")
        .run("material.library.add", json!({ "name": "Air 20 C" }))
        .studio("material_library")
        .hint("Search the material library (air, water, oils, gases, refrigerant, and your own saved materials) and add a fluid with its values and source")
        .locked(busy)
}

/// Save to library: keep the material for later cases, in the user's library file.
fn save_to_library(name: &str) -> NodeAction {
    NodeAction::kind("Save to library")
        .run("material.library.save", json!({ "material": name }))
        .hint("Keep this material in your own library, a file in your config folder that every case can add from (Add from library…)")
}

/// Assign to region…: Studio's dialog picks the parts (of a part's menu: that part to start
/// with), the region they go to, an existing one or a new one, and how their boundaries are
/// made; it runs `parts.assign` (STAR-CCM+: Assign Parts to Regions). Of a part, the region is
/// the parameter to fill; of a folder, an agent gives every parameter.
fn assign_parts(s: &Setup, part: Option<&str>, busy: bool) -> NodeAction {
    let label = if part.is_some() { "Assign to region…" } else { "Assign parts to a region…" };
    let a = NodeAction::kind(label)
        .studio("assign_parts")
        .hint("Pick parts and a region, an existing one or a new one: their surfaces leave the boundaries they are in and keep their conditions in the region's")
        .locked(busy)
        .unless(s.parts.is_empty().then(|| "The case has no part yet: import one first (Import part)".to_string()));
    match part {
        Some(p) => a.run("parts.assign", json!({ "parts": [p] })).fill("region"),
        None => NodeAction { command: Some("parts.assign".into()), ..a },
    }
}

/// The Stopping criteria folder's Enable all and Disable all: every criterion on or off, as one
/// undo step (also while the case runs).
fn enable_all(case: &Case) -> [NodeAction; 2] {
    let entry = |label: &str, on: bool| {
        let why = if case.stopping.is_empty() {
            Some("The case has no stopping criteria: add one with New stopping criterion".to_string())
        } else {
            case.stopping.iter().all(|c| c.enabled == on).then(|| format!("Every stopping criterion is {} already", if on { "on" } else { "off" }))
        };
        let hint = format!("Switch every stopping criterion {}, as one undo step", if on { "on" } else { "off" });
        NodeAction::kind(label).run("stopping.enable_all", json!({ "enabled": on })).hint(hint).unless(why)
    };
    [entry("Enable all", true), entry("Disable all", false)]
}

/// An object of the case's lists: a mesh, stopping criterion, report, plot, scene, derived part,
/// field function or parameter.
fn object(case: &Case, path: &str, kind: Kind, name: &str, st: State) -> Vec<NodeAction> {
    // meshes and parameters are part of the set-up a run locks
    let locked = st.busy && matches!(kind, Kind::Mesh | Kind::Parameter);
    let id = json!({"kind": kind, "name": name});
    let mut v = vec![if matches!(kind, Kind::Monitor | Kind::Scene | Kind::Table) { open() } else { edit() }];
    v.push(match kind {
        Kind::Mesh => new_entry(&New { label: "New mesh", command: "mesh.add", params: None, why_not: None }, st.busy),
        Kind::Stop => new_entry(&New { label: "New stopping criterion", command: "stopping.add", params: None, why_not: None }, st.busy),
        Kind::Report => new_entry(&New { label: "New report", command: "report.add", params: None, why_not: None }, st.busy),
        Kind::Monitor => new_entry(&New { label: "New plot", command: "monitor.add", params: None, why_not: None }, st.busy),
        Kind::Scene => new_entry(&New { label: "New scene", command: "scene.add", params: None, why_not: None }, st.busy),
        Kind::DerivedPart => new_entry(&New { label: "New derived part", command: "derived_part.add", params: None, why_not: None }, st.busy),
        Kind::FieldFunction => new_entry(&New { label: "New field function", command: "field_function.add", params: Some(new_field_function(case)), why_not: None }, st.busy),
        Kind::Table => new_entry(&New { label: "Import CSV…", command: "table.import", params: None, why_not: None }, st.busy),
        Kind::Parameter => new_entry(&New { label: "New parameter", command: "parameter.add", params: Some(new_parameter(case)), why_not: None }, st.busy),
    });
    if kind == Kind::Table {
        v.push(new_entry(&new_extracted_table(case), st.busy));
    }
    let mut rn = id.clone();
    rn["new_name"] = json!("");
    v.push(rename("object.rename", rn, "new_name").locked(locked));
    v.push(duplicate("object.duplicate", id.clone()).locked(locked));
    // a file table's rows are in its file: a copy of it is Duplicate; an extracted table is
    // only what it reads, and copies to another case
    let file_table = kind == Kind::Table && case.tables.by_name(name).is_some_and(|t| t.extract.is_none());
    v.push(if file_table { no_copy("The data is in the table's file: use Duplicate") } else { copy(path) });
    v.push(paste(None));
    let refused = match kind {
        Kind::Mesh if case.meshes.len() == 1 => Some("The case needs at least one mesh: add another first".to_string()),
        Kind::Parameter => {
            let users = case.parameter_users(name);
            let them = if users.len() == 1 { "it" } else { "them" };
            (!users.is_empty()).then(|| format!("Used by {}: unbind {them} or change {them} first", users.join(", ")))
        }
        _ => None,
    };
    v.push(delete("object.delete", id).locked(locked).unless(refused));
    if let Some(folder) = crate::groups::folder_of(kind) {
        v.extend(group_items(case, folder, "object.group", id_with(&json!({"kind": kind}), "names", json!([name])), name, false));
    }
    let run = case.solver.method.run_kind();
    match kind {
        Kind::Mesh => {
            if let Some(m) = case.meshes.by_name(name) {
                let used = case.solver.mesh == name;
                let why = if used {
                    Some("It is the solver's mesh".to_string())
                } else if !m.kind.fits(&case.solver.method) {
                    Some("This kind of mesh does not suit the solver".to_string())
                } else {
                    None
                };
                v.push(NodeAction::kind("Use for the solver").run("solver.use_mesh", json!({ "mesh": name })).locked(st.busy).unless(why));
                // a file mesh is read as it is; the others are made around the part first
                let file = matches!(m.kind, MeshKind::Polyhedral { source: PolySource::File { .. } });
                let no_part = (!st.has_part && !file).then(|| NO_PART.to_string());
                v.push(NodeAction::kind("Check mesh").run("mesh.check", json!({ "mesh": name })).studio("check_mesh").hint(CHECK_HINT).unless(no_part.clone()));
                // any polyhedral mesh is written as it is; an automated one waits for its generated mesh
                // (writing it from here would mesh it on the spot)
                let ungenerated = automated(case, name) && m.generated.is_none();
                let why = if !matches!(m.kind, MeshKind::Polyhedral { .. }) {
                    Some("A lattice is laid out by its solver at each run: there is no mesh to write".to_string())
                } else if ungenerated {
                    Some("Generate the mesh first: what is written is the generated mesh".to_string())
                } else {
                    no_part.clone()
                };
                let export = |label: &'static str, format: &str, hint: &'static str| NodeAction::kind(label).run("mesh.export", json!({ "mesh": name, "format": format })).fill("path").studio("export_mesh").hint(hint);
                let items = vec![
                    export("For ParaView (VTU)…", "vtu", "One .vtu file of the mesh, with its cells and boundaries, to open in ParaView"),
                    export("As an OpenFOAM polyMesh folder…", "openfoam", "The mesh as the points, faces, owner, neighbour and boundary files of an OpenFOAM polyMesh folder"),
                ];
                v.push(NodeAction::kind("Export mesh").items(items).hint("Write the mesh to a file: a save dialog asks where").unless(why));
                if automated(case, name) {
                    v.push(new_control(name, Role::Kind, st));
                    v.push(new_zone(name, Role::Kind, st));
                }
            }
        }
        Kind::Stop => {
            if let Some(c) = case.stopping.by_name(name) {
                let label = if c.enabled { "Disable" } else { "Enable" };
                let hint = if c.enabled { "The run no longer checks it" } else { "The run checks it again" };
                v.push(NodeAction::kind(label).run("stopping.enable", json!({"name": name, "enabled": !c.enabled})).hint(hint));
            }
        }
        Kind::Report => {
            let x_axis = serde_json::to_value(XAxis::of_run(run)).unwrap_or_default();
            let plot = json!({"monitor": {"name": format!("{name} monitor"), "reports": [name], "x_axis": x_axis, "residuals": false}});
            v.push(NodeAction::kind("Create monitor plot").run("monitor.add", plot).hint("A plot of this report as the run goes"));
            let stop = StopCriterion::new(converged_default(name, run, st.pass_time));
            v.push(NodeAction::kind("Stop when converged").run("stopping.add", json!({ "criterion": stop })).hint("Stop the run when this report settles"));
            // the report's other criteria, as the New stopping criterion menu offers them
            let others: Vec<NodeAction> = [("Below / above a value", "report_limit"), ("Standard deviation", "standard_deviation"), ("Relative change", "relative_change")]
                .into_iter()
                .filter_map(|(label, which)| {
                    let kind = report_criterion(which, name, run, st.pass_time)?;
                    let hint = format!("Adds a stopping criterion: {}. Its panel sets the numbers.", kind.describe());
                    Some(NodeAction::kind(label).run("stopping.add", json!({ "criterion": StopCriterion::new(kind) })).hint(hint))
                })
                .collect();
            v.push(NodeAction::kind("More stopping criteria").items(others).hint("Stop the run on this report's value, its standard deviation or its relative change"));
            // a report of this one's values through the run, over all samples until its panel
            // picks another window
            let stats: Vec<NodeAction> = SampleStat::ALL
                .into_iter()
                .map(|stat| {
                    let kind = ReportKind::Statistic { of: name.to_string(), statistic: stat, window: Window::All, unit: String::new() };
                    let report = Report::new(&format!("{} of {name}", stat.label()), kind);
                    NodeAction::kind(stat.label()).run("report.add", json!({ "report": report })).hint(format!("A new report: the {} of this report over all samples, as the run goes", stat.label().to_lowercase()))
                })
                .collect();
            v.push(NodeAction::kind("Create statistic").items(stats).hint(STATISTIC_HINT));
            if !case.monitors.is_empty() {
                let items: Vec<NodeAction> = case
                    .monitors
                    .iter()
                    .filter(|m| !m.reports.iter().any(|r| r == name))
                    .map(|m| {
                        let mut reports = m.reports.clone();
                        reports.push(name.to_string());
                        NodeAction::kind(m.name.clone()).run("monitor.set_reports", json!({"name": m.name, "reports": reports}))
                    })
                    .collect();
                let why = items.is_empty().then(|| "Every plot shows it already".to_string());
                v.push(NodeAction::kind("Add to plot").items(items).unless(why));
            }
        }
        Kind::Monitor => {
            if let Some(m) = case.monitors.by_name(name) {
                // an XY plot draws fields on parts, which its panel picks
                let xy = m.xy.is_some().then(|| "An XY plot shows fields on line probes, derived surfaces and boundaries: its panel picks them".to_string());
                let items: Vec<NodeAction> = case
                    .reports
                    .iter()
                    .map(|r| {
                        let on = m.reports.contains(&r.name);
                        // the reports it shows, in the order of the Reports folder, with this one switched
                        let reports: Vec<&String> = case.reports.iter().map(|x| &x.name).filter(|x| if **x == r.name { !on } else { m.reports.contains(x) }).collect();
                        NodeAction::kind(r.name.clone()).run("monitor.set_reports", json!({"name": name, "reports": reports})).checked(on)
                    })
                    .collect();
                let xy = xy.or_else(|| m.histogram.is_some().then(|| "A histogram shows how a field's values spread: its panel picks the field and parts".to_string()));
                let why = xy.or_else(|| items.is_empty().then(|| "Add a report first".to_string()));
                v.push(NodeAction { multiple: true, ..NodeAction::kind("Reports shown").items(items).unless(why) });
            }
        }
        Kind::Scene => {
            if let Some(s) = case.scenes.by_name(name) {
                if matches!(s.kind, SceneKind::Field(_) | SceneKind::VelocityHorizontal | SceneKind::VelocityVertical) {
                    v.push(NodeAction::kind("Render in Blender…").studio("render_in_blender").hint("A photo-realistic picture or video of this scene"));
                }
            }
        }
        Kind::DerivedPart => {
            v.push(show_in_scene(case, path));
            // a line probe's values against the distance along it, as a plot of the Plots folder
            let line = case.derived_parts.by_name(name).is_some_and(|d| matches!(d.shape, fluidcraft_case::scene::PartShape::Line { .. }));
            let plot = json!({"type": "xy", "name": format!("{name} plot"), "parts": [name], "x": "distance", "fields": ["Velocity"]});
            let why = (!line).then(|| "Only a line probe: an XY plot of any derived part is made with Plots > New plot > XY plot".to_string());
            v.push(NodeAction::kind("Plot along line").run("plot.add", plot).hint("An XY plot of the speed along this line probe, against the distance from its start; its panel picks other fields").unless(why));
            v.push(extract_to_table(case, name));
        }
        Kind::Table if case.tables.by_name(name).is_some_and(|t| t.extract.is_some()) => {
            v.push(NodeAction::kind("Extract").run("table.extract", json!({ "name": name })).studio("extract_table").hint("Read its rows again from the solution, and show them"));
            // Studio asks for the file; an agent gives it to table.export
            v.push(NodeAction::kind("Export CSV…").studio("export_table").hint("Write its rows to a CSV file: X, Y, Z and a column per field, with the units in the headings (table.export)"));
        }
        Kind::FieldFunction | Kind::Parameter => {}
        Kind::Table => {
            if let Some(t) = case.tables.by_name(name) {
                let why = (t.source.is_empty()).then(|| "The table has no source file: table.reload with a path".to_string());
                v.push(NodeAction::kind("Reload file").run("table.reload", json!({"name": name})).hint("Read the file again: the rows are replaced and plots that draw the table follow").unless(why));
                // a column pair of the table on a plot: the first column against each other one
                let plots: Vec<NodeAction> = case
                    .monitors
                    .iter()
                    .filter(|m| !m.residuals)
                    .flat_map(|m| {
                        t.columns.iter().skip(1).map(move |c| {
                            let drawn = m.tables.iter().any(|x| x.table == name && x.y == c.name);
                            let mut p = json!({"name": m.name, "table": name, "y": c.name});
                            p["remove"] = json!(drawn);
                            NodeAction::kind(format!("{}: {} against {}", m.name, c.name, t.columns[0].name)).run("monitor.table_series", p).checked(drawn)
                        })
                    })
                    .collect();
                let why = if t.columns.len() < 2 {
                    Some("The table needs two columns to plot".to_string())
                } else {
                    plots.is_empty().then(|| "Add a plot first (a plot of reports)".to_string())
                };
                v.push(NodeAction { multiple: true, ..NodeAction::kind("Show in plot").items(plots) }.hint("Draw its measurements beside the results of a plot").unless(why));
            }
        }
    }
    v.extend(moves(case, kind, name, locked));
    v
}

/// New extracted table: the pressure and the velocity's X, Y and Z, on parts picked in its panel.
fn new_extracted_table(case: &Case) -> New {
    New { label: "New extracted table", command: "table.add", params: Some(json!({ "table": crate::tables::new_table(case, vec![]) })), why_not: None }
}

/// Extract values to table: a new table of the pressure and the velocity's X, Y and Z on a
/// boundary or derived part, a row per face centre (STAR-CCM+: an XYZ internal table on it).
fn extract_to_table(case: &Case, part: &str) -> NodeAction {
    NodeAction::kind("Extract values to table")
        .run("table.add", json!({ "table": crate::tables::new_table(case, vec![part.to_string()]) }))
        .hint("A table of the pressure and the velocity at its faces, with X, Y and Z, read from the solution: copy the rows or export them as CSV")
}

/// Show in scene: a submenu of New scene (a field scene of its own) and every field scene (a
/// surfaces displayer of it added there, coloured like the scene's first displayer); Studio then
/// opens the scene. `path` is the node's tree path, which names it exactly. Scenes change while
/// a run goes, so it is never locked; greyed when there is nothing to draw (a side of the domain
/// on a lattice), and in a scene with a displayer of the same surfaces already.
fn show_in_scene(case: &Case, path: &str) -> NodeAction {
    use fluidcraft_case::scene::Shape;
    let a = NodeAction::kind("Show in scene").hint("Draw it in a field scene: a new one, or one there is, coloured like that scene's first displayer");
    let item = [path.to_string()];
    let made = crate::scenes::shown_surfaces(case, &item).and_then(|(s, _)| Ok((s, crate::scenes::scene_showing(case, &item)?)));
    let (surfaces, scene) = match made {
        Ok(x) => x,
        Err(e) => return a.unless(Some(sentence(&e))),
    };
    let mut items = vec![NodeAction::kind("New scene").run("scene.add", json!({ "scene": scene })).studio("show_in_scene").hint("A field scene that shows it, opened as a tab")];
    for s in case.scenes.iter() {
        let SceneKind::Field(f) = &s.kind else { continue };
        let same = f.displayers.iter().find(|d| matches!(&d.shape, Shape::Surfaces { names } if names.len() == surfaces.len() && names.iter().all(|n| surfaces.contains(n))));
        let why = same.map(|d| format!("Shown there already, by its displayer \"{}\"", d.name));
        let add = NodeAction::kind(s.name.clone()).run("scene.add_displayer", json!({"scene": s.name, "parts": item})).studio("show_in_scene");
        items.push(add.hint("Add a displayer of it there, coloured like the scene's first displayer, and open the scene").unless(why));
    }
    a.items(items)
}

/// `s` as a sentence: its first letter a capital.
fn sentence(s: &str) -> String {
    let mut c = s.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// What a mesh is made around: a mesh check and a new refinement zone wait for it.
const NO_PART: &str = "Import a part first: the mesh is made around it";

/// What Check mesh does.
const CHECK_HINT: &str = "Every quality check of the mesh a run would use, with the limit it is judged by: cells, extents along X, Y and Z, cell volumes, non-orthogonality, skewness, volume change, aspect ratio and the surfaces";

/// New surface control of automated mesh `mesh`, as an entry of `role` (New in the menus of its
/// surface controls, the mesh's own item in the mesh's menu).
fn new_control(mesh: &str, role: Role, st: State) -> NodeAction {
    NodeAction::new(role, "New surface control")
        .run("mesh.control.add", json!({ "mesh": mesh }))
        .hint("Give some surfaces of the parts a cell size of their own, or no prism layers")
        .locked(st.busy)
}

/// New refinement zone of automated mesh `mesh`, as an entry of `role`: a ball at the parts,
/// so the part must be there.
fn new_zone(mesh: &str, role: Role, st: State) -> NodeAction {
    NodeAction::new(role, "New refinement zone")
        .run("mesh.zone.add", json!({ "mesh": mesh }))
        .hint("A sphere, box or cylinder with cells of its own size, where the flow needs finer cells: a nose, a gap, a jet, a propeller")
        .locked(st.busy)
        .unless((!st.has_part).then(|| "Import a part first: a new zone is placed at the parts".to_string()))
}

/// What `object.set` takes to give scene `scene` the displayers `f` makes of its own: the scene
/// as it is, with the displayers changed.
fn scene_with(case: &Case, scene: &str, change: impl FnOnce(&mut Vec<Value>)) -> Option<Value> {
    let mut j = serde_json::to_value(case.scenes.by_name(scene)?).ok()?;
    change(j.get_mut("displayers")?.as_array_mut()?);
    Some(json!({"kind": "scene", "name": scene, "object": j}))
}

/// A displayer of a field scene: shown or hidden, and deleted, with `object.set` of its scene
/// (so Ctrl+Z brings the scene back as it was); its name and everything else are its
/// properties, in the scene's editor. Scenes can change while a case runs.
fn displayer(case: &Case, scene: &str, i: usize, _st: State) -> Vec<NodeAction> {
    let shown = field_scene(case, scene).and_then(|f| f.displayers.get(i)).is_none_or(|d| d.visible);
    let toggle = scene_with(case, scene, |v| {
        if let Some(d) = v.get_mut(i) {
            d["visible"] = json!(!shown);
        }
    });
    let gone = scene_with(case, scene, |v| {
        if i < v.len() {
            v.remove(i);
        }
    });
    let word = "Part of its scene";
    let mut hide = NodeAction::kind(if shown { "Hide" } else { "Show" }).hint("Draw it in the scene, or not: its settings stay (the eye in the tree)");
    if let Some(p) = toggle {
        hide = hide.run("object.set", p);
    }
    let mut del = delete("object.set", gone.unwrap_or(Value::Null)).hint("Take it out of the scene; Ctrl+Z brings it back");
    if field_scene(case, scene).is_none_or(|f| f.displayers.len() < 2) {
        del = no_delete("A scene keeps at least one displayer: delete the scene instead");
    }
    vec![
        edit(),
        no_rename(format!("{word}: change its name in its properties")),
        no_duplicate(format!("{word}: add another to the scene with Show in scene")),
        no_copy(format!("{word}: copy the scene to take it along")),
        paste(None),
        del,
        hide,
    ]
}

fn control(mesh: &str, name: &str, st: State) -> Vec<NodeAction> {
    vec![
        edit(),
        new_control(mesh, Role::New, st),
        rename("mesh.control.set", json!({"mesh": mesh, "name": name, "rename": ""}), "rename").locked(st.busy),
        no_duplicate("Add another with New surface control"),
        no_copy("Copy the mesh to take its surface controls along"),
        paste(None),
        delete("mesh.control.delete", json!({"mesh": mesh, "name": name})).locked(st.busy),
    ]
}

/// A refinement zone of automated mesh `mesh`: renamed, duplicated (a copy in the same place,
/// "<name> copy") and deleted with the `mesh.zone.*` commands.
fn zone(case: &Case, mesh: &str, name: &str, st: State) -> Vec<NodeAction> {
    let list = zones(case, mesh).unwrap_or_default();
    let copy = list.iter().find(|z| z.name == name).map(|z| {
        let free = |n: &String| list.iter().all(|x| &x.name != n);
        let base = format!("{name} copy");
        let named = std::iter::once(base.clone()).chain((2..).map(|k| format!("{base} {k}"))).find(free).expect("a free name");
        json!({"mesh": mesh, "name": named, "shape": z.shape, "size": z.size})
    });
    vec![
        edit(),
        new_zone(mesh, Role::New, st),
        rename("mesh.zone.set", json!({"mesh": mesh, "name": name, "rename": ""}), "rename").locked(st.busy),
        match copy {
            Some(p) => duplicate("mesh.zone.add", p).hint("A copy in the same place, named … copy").locked(st.busy),
            None => no_duplicate("Add another with New refinement zone"),
        },
        no_copy("Copy the mesh to take its refinement zones along"),
        paste(None),
        delete("mesh.zone.delete", json!({"mesh": mesh, "name": name})).locked(st.busy),
    ]
}

fn solver(case: &Case, st: State) -> Vec<NodeAction> {
    let one = "A case has one solver";
    let mut v = vec![edit(), no_rename("A case has one solver: it has no name of its own"), no_duplicate(one), no_copy(one), paste(None), no_delete(one)];
    let switch: Vec<NodeAction> = solver_choices(case)
        .into_iter()
        .map(|(t, m)| {
            let on = case.solver.method == m;
            NodeAction::kind(t).run("solver.set", switch_to(&m)).checked(on)
        })
        .collect();
    v.push(NodeAction::kind("Switch solver").items(switch).locked(st.busy));
    let meshes: Vec<NodeAction> = case
        .meshes
        .iter()
        .map(|m| {
            let why = (!m.kind.fits(&case.solver.method)).then(|| "This kind of mesh does not suit the solver".to_string());
            NodeAction::kind(format!("{}  ({})", m.name, m.kind.describe())).run("solver.use_mesh", json!({ "mesh": m.name })).checked(case.solver.mesh == m.name).unless(why)
        })
        .collect();
    v.push(NodeAction::kind("Mesh").items(meshes).locked(st.busy));
    if let SolverMethod::Lbm { collision, gpu } = case.solver.method {
        let on: Vec<NodeAction> = [("GPU", true), ("CPU", false)]
            .into_iter()
            .map(|(t, g)| NodeAction::kind(t).run("solver.set", json!({"method": SolverMethod::Lbm { collision, gpu: g }})).checked(gpu == g))
            .collect();
        v.push(NodeAction::kind("Run on").items(on).locked(st.busy));
    }
    if matches!(case.solver.method, SolverMethod::FvRans { .. }) {
        use fluidcraft_case::numerics::RunDevice;
        let set = case.solver.numerics.device;
        let on: Vec<NodeAction> = [("Automatic", None), ("GPU", Some(RunDevice::Gpu)), ("CPU", Some(RunDevice::Cpu))]
            .into_iter()
            .map(|(t, d)| match d {
                Some(d) => NodeAction::kind(t).run("value.set", json!({"node": "solvers/solver", "field": "device", "value": d.id()})).checked(set == Some(d)),
                None => NodeAction::kind(t).run("value.reset", json!({"node": "solvers/solver", "field": "device"})).checked(set.is_none()),
            })
            .collect();
        v.push(NodeAction::kind("Run on").items(on).locked(st.busy));
    }
    v
}

/// What `solver.set` takes to switch to `method` from a menu: the finite-volume solver without its turbulence model, so
/// that one you picked stays and an automatic one still follows the flow.
pub fn switch_to(method: &SolverMethod) -> Value {
    let mut m = json!(method);
    if let Some(m) = m.as_object_mut() {
        m.remove("turbulence");
    }
    json!({ "method": m })
}

/// The solver methods to switch between. Finite volume keeps the turbulence model the case
/// has (k-ω SST when it has none); the model itself is picked in the solver's properties.
pub fn solver_choices(case: &Case) -> Vec<(String, SolverMethod)> {
    let gpu = case.gpu() || !matches!(case.solver.method, SolverMethod::Lbm { .. });
    // the accuracy (collision) model is chosen automatically, or as picked under Details
    let collision = match case.solver.method {
        SolverMethod::Lbm { collision, .. } => collision,
        _ => case.solver.collision_choice.as_ref().map_or(case.tunnel.collision, |c| c.value),
    };
    let turbulence = match case.solver.method {
        SolverMethod::FvRans { turbulence, .. } => turbulence,
        _ => RansModel::KOmegaSst,
    };
    let fv = |time: TimeScheme, what: &str| (format!("Finite volume RANS, {what}, {}", turbulence.label()), SolverMethod::FvRans { time, turbulence });
    let flux = match case.solver.method {
        SolverMethod::FvDensity { flux, .. } => flux,
        _ => fluidcraft::case::GasFlux::default(),
    };
    vec![
        ("Lattice Boltzmann: transient, fast on a GPU".into(), SolverMethod::Lbm { collision, gpu }),
        fv(TimeScheme::Steady, "steady"),
        fv(TimeScheme::Transient, "transient"),
        ("Finite volume, density based: compressible (shocks), steady, inviscid, laminar or k-ω SST".into(), SolverMethod::FvDensity { flux, time: TimeScheme::Steady }),
        ("Finite volume, density based: compressible (shocks), transient, inviscid, laminar or k-ω SST".into(), SolverMethod::FvDensity { flux, time: TimeScheme::Transient }),
    ]
}

/// The kind items of a part: conduct heat inside it, couple it to a structure.
fn part_items(s: &Setup, part: Option<&str>, busy: bool) -> Vec<NodeAction> {
    let mut v = vec![];
    if let Some(solid) = part.and_then(|p| solid_for_part(s, p)) {
        v.push(NodeAction::kind("Conduct heat inside it").run("solid.add", solid).hint("Make its inside a solid that conducts heat (conjugate heat transfer)").locked(busy));
    }
    v.push(NodeAction { command: Some("fsi.add".into()), ..NodeAction::kind("Couple to a structure (FSI)").studio("menu").locked(busy) });
    v
}

fn tunnel_part(case: &Case, path: &str, name: &str, st: State) -> Vec<NodeAction> {
    let Some(p) = case.tunnel.parts.iter().find(|p| p.name == name) else { return vec![] };
    let copy_params = json!({"name": fluidcraft::parts::unique_name(&case.tunnel.parts, &p.name), "source": p.source, "placement": p.placement});
    let mut v = vec![
        edit(),
        new_entry(&New { label: "Add part", command: "parts.add", params: None, why_not: None }, st.busy),
        rename("parts.rename", json!({"name": name, "new_name": ""}), "new_name").locked(st.busy),
        duplicate("parts.add", copy_params).locked(st.busy),
        copy(path),
        paste(None),
        delete("parts.delete", json!({ "name": name })).locked(st.busy),
    ];
    v.extend(vary(case, name).map(|a| a.locked(st.busy)));
    v.extend(part_items(&case.setup, Some(name), st.busy));
    v.extend(lids(case, p).map(|a| a.locked(st.busy)));
    v.push(show_in_scene(case, path));
    v
}

/// Opening the parameter study with a value of part `name` as an input.
fn vary(case: &Case, name: &str) -> Option<NodeAction> {
    let target = crate::study::first_of_part(case, name)?;
    let a = NodeAction::kind("Vary in a parameter study…")
        .studio("study_part")
        .hint("Try several values of this part: how it is turned, how large it is, or another file in its place");
    Some(NodeAction { params: Some(json!({ "target": target })), ..a })
}

/// Closing the openings of part `p` with lids, or taking them off again. None for a shape or
/// buildings, which have no openings; greyed for a part that is seen to have no hollow.
fn lids(case: &Case, p: &fluidcraft::parts::Part) -> Option<NodeAction> {
    use fluidcraft::parts::PartSource;
    if p.surface_ops.iter().any(|o| matches!(o, fluidcraft::surfaceops::SurfaceOp::CloseOpenings { .. })) {
        let a = NodeAction::kind("Take the lids off").run("part.surface.close_openings", json!({"part": p.name, "remove": true}));
        return Some(a.hint("The openings of the part are open again, and the lids are no surfaces of it"));
    }
    let own = || {
        let Some(g) = crate::session::case_part_geometry(case) else { return vec![] };
        let of: Vec<bool> = g.groups.iter().map(|n| n.strip_prefix(&p.name).is_some_and(|r| r.starts_with('/'))).collect();
        g.tris.iter().zip(&g.tri_group).filter(|(_, k)| of.get(**k as usize) == Some(&true)).map(|(t, _)| *t).collect()
    };
    matches!(p.source, PartSource::Discrete { .. } | PartSource::Parametric { .. }).then(|| {
        let none = fluidcraft::inside::has_hollow(p, std::path::Path::new("."), own) == Some(false);
        NodeAction::kind("Close the openings with lids")
            .run("part.surface.close_openings", json!({ "part": p.name }))
            .unless(none.then(|| "It has no hollow to close: an opening is a hole in a flat face, such as the end of a pipe, or the free edge of a sheet".to_string()))
            .hint("A flat lid on each end of a pipe and each port of a valve or a tank, a surface of its own that the flow inside comes in or goes out through (STAR-CCM+: Fill Holes)")
    })
}

/// The surfaces of part `part` of the wind tunnel, or of the case's one STL part (which the
/// surface operations make a part of its own), without the part's name; `None` for no such part.
pub fn part_surfaces(case: &Case, part: &str) -> Option<Vec<String>> {
    if let Some(p) = case.tunnel.parts.iter().find(|p| p.name == part) {
        return p.surface_names(std::path::Path::new(".")).ok();
    }
    let own = case.tunnel.parts.is_empty() && !case.tunnel.stl.as_os_str().is_empty() && crate::commands::stl_part_name_of(case) == part;
    own.then(|| case.setup.parts.by_name(part).map(|p| p.surfaces.clone())).flatten()
}

/// A surface of a part: renamed, split by angle or apart, combined with another (STAR-CCM+:
/// Geometry > Parts > part > Surfaces). Kept on the part and replayed after a re-import.
fn part_surface(case: &Case, part: &str, surface: &str, st: State) -> Vec<NodeAction> {
    let all = part_surfaces(case, part).unwrap_or_default();
    let why = (case.tunnel.parts.is_empty()).then(|| crate::commands::stl_part_placeable(case).err()).flatten();
    let kind = |a: NodeAction| a.locked(st.busy).unless(why.clone());
    let mut v = vec![
        edit(),
        kind(rename("part.surface.rename", json!({"part": part, "from": surface, "to": ""}), "to")),
        no_duplicate("A part's surfaces come from its file: split one to have more"),
        no_copy("A part's surfaces come from its file: copy the part"),
        paste(None),
        no_delete("A part's surfaces come from its file: combine it with another, or leave it out of the boundaries"),
    ];
    v.push(
        kind(NodeAction::kind("Split by angle…").studio("split_by_angle").run("part.surface.split", json!({"part": part, "surface": surface})))
            .hint("Cut it where neighbouring triangles' normals differ by more than an angle (89 degrees to start with); Preview counts the pieces first"),
    );
    v.push(
        kind(NodeAction::kind("Split apart").run("part.surface.split", json!({"part": part, "surface": surface, "by": "apart"})))
            .hint("One surface for each piece that touches no other (STAR-CCM+: Split Non-Contiguous)"),
    );
    let others: Vec<&String> = all.iter().filter(|o| *o != surface).collect();
    if !others.is_empty() {
        let items = others.iter().map(|o| NodeAction::kind(o.as_str()).run("part.surface.combine", json!({"part": part, "surfaces": [surface, o], "into": surface}))).collect();
        v.push(kind(NodeAction::kind("Combine with").items(items)).hint("One surface of both, named after this one; boundaries on either take it"));
    }
    v
}

/// The wind tunnel's one part, before it is made of parts: its STL file.
/// A child of the solver: its numerics are edited in its panel; it is not made or removed, it
/// follows the models the run uses.
fn solver_part(p: fluidcraft_case::numerics::SolverPart) -> Vec<NodeAction> {
    let why = format!("{} is part of the solver, which has it while the run uses it", p.label());
    vec![edit(), no_rename(why.clone()), no_duplicate(why.clone()), no_copy(why.clone()), paste(None), no_delete(why)]
}

fn stl(case: &Case, st: State) -> Vec<NodeAction> {
    let mut v = vec![
        edit(),
        new_entry(&New { label: "Add part", command: "parts.add", params: None, why_not: None }, st.busy),
        no_rename("The part is named after its STL file"),
        no_duplicate("Add the file again as a part (Add part) to have it twice"),
        no_copy("A part read from an STL file is not copied: add the file as a part where you need it"),
        paste(None),
        no_delete("Replace it with another STL, or add parts"),
        NodeAction::kind("Replace with another STL…").studio("import_stl").hint("Read another STL file as the case's part").locked(st.busy),
    ];
    let part = case.setup.parts.get(0).map(|p| p.name.clone());
    if let Some(p) = &part {
        v.push(assign_parts(&case.setup, Some(p), st.busy));
    }
    v.extend(vary(case, &crate::commands::stl_part_name_of(case)).map(|a| a.locked(st.busy)));
    v.extend(part_items(&case.setup, part.as_deref(), st.busy));
    if let Some(p) = &part {
        v.push(show_in_scene(case, &format!("geometry/{p}")));
    }
    v
}

/// What a setup object's list adds, for its New entry (and its folder's).
fn setup_new(s: &Setup, kind: SetupKind) -> Option<New> {
    match kind {
        SetupKind::Material => new_with("New material", "material.add", new_material()),
        SetupKind::Physics => new("New physics", "physics.add"),
        SetupKind::Region | SetupKind::Boundary => new("New boundary", "boundary.add"),
        SetupKind::Zone => new("New zone", "zone.add"),
        SetupKind::Periodic | SetupKind::Interface => new("New periodic pair or interface", "periodic.add"),
        SetupKind::Body => new_with("New body", "body.add", json!({ "body": new_body(s) })),
        SetupKind::Panels => new_panels(s),
        SetupKind::Frame => new_frame(),
        SetupKind::Solid => new("New solid", "solid.add"),
        SetupKind::Fsi => new("New FSI coupling", "fsi.add"),
        SetupKind::Injector => new_injector(),
        SetupKind::Part => None,
    }
}

fn setup_object(case: &Case, path: &str, kind: SetupKind, name: &str, region: Option<&str>, st: State) -> Vec<NodeAction> {
    let s = &case.setup;
    let busy = st.busy;
    let mut id = json!({"kind": kind, "name": name});
    if let Some(r) = region {
        id["region"] = json!(r);
    }
    let mut v = vec![edit()];
    if let Some(n) = setup_new(s, kind) {
        v.push(new_entry(&n, busy));
    }
    if kind == SetupKind::Frame {
        v.extend(new_cylindrical_frame().map(|n| new_entry(&n, busy)));
    }
    let mut rn = id.clone();
    rn["new_name"] = json!("");
    v.push(rename("setup.rename", rn, "new_name").locked(busy));
    // a copy of a region or a part is made as the other copies are: right after the original
    v.push(match (kind, setup_copy(s, kind, name, region)) {
        (SetupKind::Part, _) if !case.tunnel.parts.is_empty() => no_duplicate("Duplicate a part of this wind tunnel in the Geometry folder: its parts are the tunnel's"),
        (SetupKind::Region | SetupKind::Part, _) => duplicate("setup.duplicate", id.clone()).locked(busy),
        (SetupKind::Solid, None) => no_duplicate("Every part conducts heat already: a thin wall's copy needs a wall surface"),
        (_, Some(_)) => duplicate("setup.duplicate", id.clone()).locked(busy),
        (_, None) => no_duplicate("It cannot be duplicated"),
    });
    v.push(match kind {
        SetupKind::Region => no_copy("A region holds its parts: make another with New region, in the Regions folder's menu"),
        SetupKind::Part => no_copy("A part comes from its file: import another file for a second part"),
        _ => copy(path),
    });
    let paste_into = match kind {
        SetupKind::Region => Some(name),
        _ => region,
    };
    v.push(paste(paste_into));
    v.push(delete("setup.delete", id.clone()).locked(busy));
    v.extend(setup_moves(s, kind, name, region, &id, busy));
    match kind {
        SetupKind::Part => {
            v.push(NodeAction::kind("Replace with another STL…").studio("import_stl").hint("Read another STL file as the case's part").locked(busy));
            v.push(assign_parts(s, Some(name), busy));
            v.extend(vary(case, name).map(|a| a.locked(busy)));
            v.push(show_in_scene(case, path));
        }
        SetupKind::Boundary => {
            let r = region.unwrap_or_default();
            v.extend(boundary_items(s, r, name, busy));
            v.extend(group_items(case, &format!("regions/{r}/boundaries"), "setup.group", json!({"region": r, "names": [name]}), name, busy));
            v.push(show_in_scene(case, path));
            v.push(extract_to_table(case, name));
        }
        SetupKind::Region if s.regions.get(0).is_some_and(|r| r.name == name && r.sea_mesh.is_none()) => {
            let inside = case.fluid_inside();
            let side = |label: &str, domain: Value, on: bool, hint: &str| NodeAction::kind(label).run("region.set", json!({"name": name, "domain": domain})).checked(on).hint(hint);
            v.push(
                NodeAction::kind("Where the fluid is")
                    .items(vec![
                        side("Around the parts", json!({"fluid": "around", "automatic": true}), !inside, "In a box around the parts, as in a wind tunnel"),
                        side("Inside the parts", json!({"fluid": "inside"}), inside, "In a pipe, a duct, a valve or a tank: its openings get lids, which become the inlet and the outlets"),
                    ])
                    .locked(busy),
            );
            let why = if inside {
                Some("The fluid is inside the parts: only their openings let anything in")
            } else {
                s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics)).is_some_and(|p| !matches!(p.phases, Phases::Single { .. })).then_some("It is for one fluid, and this physics has two")
            };
            let still = |label: &str, ground: bool, hint: &str| NodeAction::kind(label).run("case.still_air", json!({"region": name, "ground": ground})).hint(hint);
            v.push(
                NodeAction::kind("Let the air stand still")
                    .items(vec![
                        still("On the ground", true, "Without a wind, for a fire, a warm body or a gas that rises or sinks: the domain ends at the parts' lowest point with a floor, its other sides open, the fluid starts at rest, and a run in time counts seconds"),
                        still("With air on all sides", false, "The same for parts that hang in the air: the domain goes on under them, and is open there too"),
                    ])
                    .unless(why.map(str::to_string))
                    .locked(busy),
            );
        }
        SetupKind::Material => v.push(save_to_library(name)),
        SetupKind::Solid => v.extend(report_temperature(case, name, busy)),
        SetupKind::Physics => {
            v.push(NodeAction::kind("Models…").run("physics.choices", json!({ "name": name })).studio("models").hint("Every model group of this physics on one page: the chosen model, the other choices greyed with the reason, and which are automatic"));
        }
        SetupKind::Body => {
            if let Some(b) = s.bodies.by_name(name) {
                let mut j = serde_json::to_value(b).unwrap_or_default();
                let a = if b.launch.is_some() {
                    j.as_object_mut().map(|o| o.remove("launch"));
                    NodeAction::kind("Remove the launch").run("body.set", json!({ "body": j }))
                } else {
                    j["launch"] = new_launch(s);
                    NodeAction::kind("Add a launch from a ramp").run("body.set", json!({ "body": j })).hint("The slide along a ramp and the fall, before the CFD starts")
                };
                v.push(a.locked(busy));
                v.push(NodeAction::kind("Add a mooring line").items(mooring_lines(s, b)).hint("A line that holds the body to an anchor: a catenary of chain, a spring or a taut line").locked(busy));
            }
        }
        SetupKind::Zone => v.push(show_in_scene(case, path)),
        _ => {}
    }
    v
}

/// On a solid with a mesh of its own: a report of how hot it gets, once.
fn report_temperature(case: &Case, solid: &str, busy: bool) -> Option<NodeAction> {
    case.setup.solids.by_name(solid)?.part_name()?;
    let report = fluidcraft::case::Report::highest_temperature(solid);
    let there = case.reports.iter().find(|r| r.kind == report.kind).map(|r| format!("Report \"{}\" gives it", r.name));
    let a = NodeAction::kind("Report its highest temperature").run("report.add", json!({ "report": report }));
    Some(a.hint("How hot it gets: the value stands above the tree and in the Report values table as the run goes").unless(there).locked(busy))
}

/// The lines a body can get: a catenary line of chain, a spring or a taut line, from below its
/// centre of gravity out to an anchor (`fluidcraft_case::mooring::new_line`).
fn mooring_lines(s: &Setup, body: &fluidcraft_case::setup::Body) -> Vec<NodeAction> {
    use fluidcraft_case::mooring::{new_line, LineType};
    [(LineType::Catenary, "New catenary line (chain)"), (LineType::Spring, "New spring"), (LineType::Taut, "New taut line")]
        .into_iter()
        .map(|(kind, text)| NodeAction::kind(text).run("body.mooring_add", json!({"body": body.name, "line": new_line(s, body, kind)})))
        .collect()
}

/// A body's mooring lines: New adds another, Delete takes them all away (their panel removes
/// one).
fn mooring(case: &Case, b: &str, st: State) -> Vec<NodeAction> {
    let s = &case.setup;
    let Some(body) = s.bodies.by_name(b) else { return vec![] };
    let mut j = serde_json::to_value(body).unwrap_or_default();
    j["mooring"] = json!([]);
    let mut v = inside(&format!("the body \"{b}\""), Some(("body.set".into(), json!({ "body": j }), "Remove the mooring lines")), st);
    // New, after the default action
    v.insert(1, NodeAction::new(Role::New, "New mooring line").items(mooring_lines(s, body)).locked(st.busy));
    v
}

/// The most surfaces a boundary's menu lists one by one.
const ONE_BY_ONE: usize = 24;

/// The types boundary `b` of region `r` can have, to pick one: of all of it, or of its surface `one` alone, which then gets a
/// boundary of its own. A type starts from values that suit (its own last ones, another inlet's speed), and the status bar
/// says where they came from; one that the region's physics cannot use is greyed out with the reason.
fn types(s: &Setup, r: &str, b: &Boundary, one: Option<&str>) -> Vec<NodeAction> {
    let current = boundary_type(b).key;
    let choices = s.boundary_choices(r);
    let why_not = |key: &str| choices.iter().find(|c| c.value == key).and_then(|c| c.why_not.clone());
    let set = |key: &str| {
        let mut p = json!({"region": r, "name": b.name, "type": key});
        if let Some(one) = one {
            p["surface"] = json!(one);
        }
        p
    };
    let shown = BOUNDARY_TYPES.iter().filter(|t| t.key != "other");
    shown.map(|t| NodeAction::kind(t.label).run("boundary.type", set(t.key)).checked(t.key == current).unless(why_not(t.key).filter(|_| t.key != current))).collect()
}

/// The entry that changes what surface `surface` is, and no other surface of its boundary: for the menu where the surface
/// itself was clicked. None where its boundary has no other surface, as the boundary's own Type does the same.
pub fn surface_type(case: &Case, r: &str, b: &str, surface: &str, st: State) -> Option<NodeAction> {
    let s = &case.setup;
    let bd = s.regions.by_name(r)?.boundaries.by_name(b).filter(|b| b.surfaces.len() > 1 && b.surfaces.iter().any(|x| x == surface))?;
    let hint = format!("It gets a boundary of its own, and the others of \"{b}\" stay as they are.");
    Some(NodeAction::kind(format!("Type of \u{201c}{}\u{201d}", surface_label(surface))).items(types(s, r, bd, Some(surface))).hint(hint).locked(st.busy))
}

/// A boundary's type, splitting, combining, copying its conditions and its wave damping.
fn boundary_items(s: &Setup, r: &str, b: &str, busy: bool) -> Vec<NodeAction> {
    let Some(region) = s.regions.by_name(r) else { return vec![] };
    let Some(bd) = region.boundaries.by_name(b) else { return vec![] };
    let mut v = vec![];
    let n = bd.surfaces.len();
    let hint =
        if n > 1 { format!("What the boundary is: wall, inlet, outlet, … All its {n} surfaces become it.") } else { "What the boundary is: wall, inlet, outlet, …".into() };
    v.push(NodeAction::kind("Type").items(types(s, r, bd, None)).hint(hint).locked(busy));
    if (2..=ONE_BY_ONE).contains(&n) {
        let each = bd.surfaces.iter().map(|one| NodeAction::kind(surface_label(one)).items(types(s, r, bd, Some(one)))).collect();
        v.push(NodeAction::kind("Type of one surface").items(each).hint("That surface gets a boundary of its own, and the others stay as they are.").locked(busy));
    }
    if n > 1 {
        v.push(
            NodeAction::kind(format!("Split by surface ({})", bd.surfaces.len()))
                .run("boundary.split", json!({"region": r, "name": b}))
                .hint("One boundary per surface, each with these settings, named after its surface, to set each on its own (STAR-CCM+: Split by Surface)")
                .locked(busy),
        );
    }
    let others: Vec<&str> = region.boundaries.iter().filter(|o| o.name != b).map(|o| o.name.as_str()).collect();
    if !others.is_empty() {
        let merge = others.iter().map(|o| NodeAction::kind(*o).run("boundary.merge", json!({"region": r, "names": [b, o]}))).collect();
        v.push(NodeAction::kind("Combine with").items(merge).hint("This boundary keeps its settings and takes the other's surfaces.").locked(busy));
    }
    // Studio's dialog picks the boundaries; an agent gives them (`to`) to the command itself
    let copy = NodeAction::kind("Copy conditions to…")
        .studio("copy_conditions")
        .hint("Pick the boundaries that get this one's type and values; they keep their names and surfaces")
        .locked(busy)
        .unless(others.is_empty().then(|| "The region has no other boundary".to_string()));
    v.push(NodeAction { command: Some("boundary.copy_conditions".into()), ..copy });
    // wave damping is for a free surface (or to take off where it is)
    let waves = s.physics.by_name(&region.physics).is_some_and(|c| matches!(c.phases, Phases::FreeSurface { .. }));
    if waves || bd.damping.is_some() {
        let (label, on) = if bd.damping.is_some() { ("Remove wave damping", false) } else { ("Add wave damping", true) };
        v.push(NodeAction::kind(label).run("boundary.set", json!({"region": r, "name": b, "damping": on})).locked(busy));
    }
    v
}

fn built_in(s: &Setup, path: &str, m: &str, st: State) -> Vec<NodeAction> {
    let mut v = vec![edit()];
    if let Some(n) = setup_new(s, SetupKind::Material) {
        v.push(new_entry(&n, st.busy));
    }
    v.push(no_rename("Built-in material: duplicate it to change it"));
    v.push(match setup_copy(s, SetupKind::Material, m, None) {
        Some((cmd, p)) => duplicate(cmd, p).hint("A copy of your own, to change").locked(st.busy),
        None => no_duplicate("It cannot be duplicated"),
    });
    v.push(copy(path));
    v.push(paste(None));
    v.push(no_delete("Built-in material: it shows while a physics uses it"));
    v.push(save_to_library(m));
    v
}

fn inside(owner: &str, del: Option<(String, Value, &'static str)>, st: State) -> Vec<NodeAction> {
    let part_of = format!("Part of {owner}");
    let mut v = vec![
        edit(),
        no_rename(format!("{part_of}: it has no name of its own")),
        no_duplicate(format!("{part_of}: duplicate {owner} to have it twice")),
        no_copy(format!("{part_of}: copy {owner} to take it along")),
        paste(None),
    ];
    v.push(match del {
        Some((cmd, p, hint)) => delete(&cmd, p).hint(hint).locked(st.busy),
        None => no_delete(format!("{part_of}: change it in its properties")),
    });
    v
}

fn acoustics(st: State) -> Vec<NodeAction> {
    let one = "A case has one far-field noise set-up";
    vec![
        edit(),
        new_entry(&New { label: "New source surface", command: "acoustics.around_part", params: None, why_not: None }, st.busy),
        new_entry(&New { label: "New receiver", command: "acoustics.around_part", params: None, why_not: None }, st.busy),
        no_rename(format!("{one}: it has no name of its own")),
        no_duplicate(one),
        no_copy(one),
        paste(None),
        delete("acoustics.set", json!({ "acoustics": null })).hint("Switch far-field noise off").locked(st.busy),
    ]
}

fn noise_object(source: bool, name: &str, st: State) -> Vec<NodeAction> {
    let (new_label, word, id, key) =
        if source { ("New source surface", "source surface", "acoustics.source", "source") } else { ("New receiver", "receiver", "acoustics.receiver", "receiver") };
    let mut gone = json!({ "name": name });
    gone[key] = Value::Null;
    vec![
        edit(),
        new_entry(&New { label: new_label, command: "acoustics.around_part", params: None, why_not: None }, st.busy),
        no_rename(format!("A {word} keeps the name it was made with")),
        no_duplicate(format!("Add another with {new_label}")),
        no_copy(format!("Add another with {new_label}")),
        paste(None),
        delete(id, gone).locked(st.busy),
    ]
}

// ---------------------------------------------------------------- what the entries add

/// A copy of an object (as JSON) for its `.add` command: named "<name> copy", made by the user.
fn copy_of(mut j: Value) -> Value {
    if let Some(m) = j.as_object_mut() {
        let name = m.get("name").and_then(Value::as_str).unwrap_or("Object").to_string();
        m.insert("name".into(), json!(format!("{name} copy")));
        m.remove("provenance");
    }
    j
}

/// An object as JSON for its `.add` command, named "<name> copy" and made by the user.
fn copy_json<T: Serialize>(x: &T) -> Value {
    copy_of(serde_json::to_value(x).unwrap_or_default())
}

/// The `.add` command that duplicates a setup object, where there is one.
pub(crate) fn setup_copy(s: &Setup, kind: SetupKind, n: &str, region: Option<&str>) -> Option<(&'static str, Value)> {
    let r = region.unwrap_or_default();
    let reg = || s.regions.by_name(r);
    Some(match kind {
        SetupKind::Material => ("material.add", json!({ "material": copy_json(&s.material(n)?) })),
        SetupKind::Physics => ("physics.add", json!({ "physics": copy_json(s.physics.by_name(n)?) })),
        SetupKind::Boundary => {
            let mut j = copy_json(reg()?.boundaries.by_name(n)?);
            // a surface belongs to one boundary: the copy starts with none
            j["surfaces"] = json!([]);
            ("boundary.add", json!({"region": r, "boundary": j}))
        }
        SetupKind::Body => ("body.add", json!({ "body": copy_json(s.bodies.by_name(n)?) })),
        SetupKind::Panels => ("panels.add", json!({ "panels": copy_json(s.panels.by_name(n)?) })),
        SetupKind::Frame => ("frame.add", json!({ "frame": copy_json(s.frames.by_name(n)?) })),
        SetupKind::Zone => ("zone.add", json!({"region": r, "zone": copy_json(reg()?.zones.by_name(n)?)})),
        // a surface belongs to one pair or interface: the copy starts with none
        SetupKind::Periodic => {
            let mut j = copy_json(reg()?.periodic.by_name(n)?);
            j["side_a"] = json!([]);
            j["side_b"] = json!([]);
            ("periodic.add", json!({"region": r, "pair": j}))
        }
        SetupKind::Interface => {
            let mut j = copy_json(reg()?.interfaces.by_name(n)?);
            j["side_a"] = json!([]);
            j["side_b"] = json!([]);
            ("interface.add", json!({"region": r, "interface": j}))
        }
        SetupKind::Solid => {
            // a part or a surface bounds one solid: the copy of a part's inside takes a part that
            // is not a solid yet (without the old part's surface conditions), a thin wall's copy
            // starts on no surface
            let mut j = copy_json(s.solids.by_name(n)?);
            if j["shape"]["type"] == "part" {
                let free = s.parts.iter().find(|p| !s.solids.iter().any(|o| o.part_name() == Some(p.name.as_str())))?;
                j["shape"]["part"] = json!(free.name);
                j.as_object_mut()?.remove("boundaries");
            } else {
                j["shape"]["surfaces"] = json!([]);
            }
            ("solid.add", json!({ "solid": j }))
        }
        SetupKind::Fsi => ("fsi.add", json!({ "fsi": copy_json(s.fsi.by_name(n)?) })),
        SetupKind::Injector => ("injector.add", json!({ "injector": copy_json(s.injectors.by_name(n)?) })),
        SetupKind::Region | SetupKind::Part => return None,
    })
}

/// A parameter to start from: "Parameter1" (the first free name) = 1, to be named at once.
pub fn new_parameter(case: &Case) -> Value {
    let name = (1..).map(|i| format!("Parameter{i}")).find(|n| case.parameters.find(n).is_none()).unwrap_or_default();
    json!({"name": name, "value": "1"})
}

fn new_material() -> Value {
    json!({"material": {"name": "Material", "density": 1000.0, "viscosity": 1.0e-3}})
}

fn new_field_function(case: &Case) -> Value {
    json!({ "function": fluidcraft_case::scene::FieldFunction::new(case.field_functions.unique_name("Field function"), "mag($Velocity)") })
}

/// A body to start from: the surfaces of the first part no other body has, fixed.
pub fn new_body(s: &Setup) -> Value {
    let taken: Vec<&String> = s.bodies.iter().flat_map(|b| b.surfaces.iter()).collect();
    let surfaces: Vec<String> = s.surfaces().into_iter().filter(|x| !x.starts_with("domain/") && !taken.contains(&x)).take(1).collect();
    json!({"name": "Body", "surfaces": surfaces, "mass": 1000.0, "cg": [0.0, 0.0, 0.0], "inertia": [1000.0, 1000.0, 1000.0], "motion": {"type": "fixed"}})
}

/// A grid of hull panels on the first body's surfaces; greyed without a body.
fn new_panels(s: &Setup) -> Option<New> {
    let Some(b) = s.bodies.get(0) else { return new_after("New panel grid", "panels.add", "Add a body first: the panels are on a body's surfaces") };
    let size = serde_json::to_value(fluidcraft_case::setup::Panels::auto_size()).unwrap_or_default();
    new_with("New panel grid", "panels.add", json!({"panels": {"name": "Hull panels", "body": b.name, "surfaces": b.surfaces, "size": size}}))
}

/// A new Cartesian frame, along the global axes ("New Cartesian frame").
fn new_frame() -> Option<New> {
    new_with("New Cartesian frame", "frame.add", json!({"frame": {"name": "Frame", "body": null, "origin": [0.0, 0.0, 0.0], "x": [1.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}))
}

/// A new cylindrical frame about the global Z axis ("New cylindrical frame"): radius, angle from
/// +X and height; vectors read in it as radial, tangential and axial components.
fn new_cylindrical_frame() -> Option<New> {
    new_with(
        "New cylindrical frame",
        "frame.add",
        json!({"frame": {"name": "Cylindrical frame", "kind": "cylindrical", "body": null, "origin": [0.0, 0.0, 0.0], "x": [1.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}),
    )
}

fn new_injector() -> Option<New> {
    new_with("New injector", "injector.add", json!({ "injector": fluidcraft_case::particles::Injector::point("Injector", [0.0; 3], 1e-4, 1000.0) }))
}

/// The launch to add to a body: a 35° ramp ending at the sea's drop height.
pub fn new_launch(s: &Setup) -> Value {
    let drop = s.regions.iter().find_map(|r| r.sea_mesh.as_ref().map(|m| m.drop_height)).filter(|h| *h > 0.0).unwrap_or(10.0);
    serde_json::to_value(Launch::new(35f64.to_radians(), drop, 6.0)).unwrap_or_default()
}

/// The `solid.add` parameters that make the inside of `part` a solid that conducts heat
/// (aluminium until another material is picked); None when it is one already.
pub fn solid_for_part(s: &Setup, part: &str) -> Option<Value> {
    if s.solids.iter().any(|x| x.part_name() == Some(part)) {
        return None;
    }
    let name = s.solids.unique_name(part);
    Some(json!({"solid": {"name": name, "shape": {"type": "part", "part": part}, "material": "Aluminium"}}))
}

/// The kinds of boundary, in the order the menus offer them.
pub struct BoundaryType {
    pub key: &'static str,
    /// Its name in the type picker.
    pub label: &'static str,
    /// Its glossary word.
    pub word: &'static str,
}

pub const BOUNDARY_TYPES: [BoundaryType; 13] = [
    BoundaryType { key: "wall", label: "Wall", word: "Wall" },
    BoundaryType { key: "slip_wall", label: "Slip wall", word: "Slip wall" },
    BoundaryType { key: "inlet", label: "Inlet (velocity)", word: "Inlet" },
    BoundaryType { key: "outlet", label: "Outlet (pressure)", word: "Outlet" },
    BoundaryType { key: "symmetry", label: "Symmetry plane", word: "Symmetry" },
    BoundaryType { key: "calm_sea", label: "Calm sea (open side)", word: "Calm sea" },
    BoundaryType { key: "wave_inlet", label: "Wave inlet", word: "Wave inlet" },
    BoundaryType { key: "free_stream", label: "Free stream (compressible: Mach, pressure, temperature)", word: "Free stream" },
    BoundaryType { key: "mass_flow_inlet", label: "Mass flow inlet (kg/s)", word: "Mass flow inlet" },
    BoundaryType { key: "volume_flow_inlet", label: "Volume flow inlet (m\u{b3}/s)", word: "Volume flow inlet" },
    BoundaryType { key: "total_pressure_inlet", label: "Total-pressure inlet (stagnation)", word: "Total-pressure inlet" },
    BoundaryType { key: "outflow", label: "Flow-split outlet (outflow)", word: "Outflow" },
    BoundaryType { key: "other", label: "Other", word: "Boundary" },
];

/// What a boundary is, from its kind as the case file writes it.
pub fn boundary_type(b: &Boundary) -> &'static BoundaryType {
    let k = serde_json::to_value(&b.kind).unwrap_or_default();
    let key = match (k["type"].as_str().unwrap_or(""), k["slip"].as_bool().unwrap_or(false)) {
        ("wall", true) => "slip_wall",
        ("wall", false) => "wall",
        (t @ ("inlet" | "outlet" | "symmetry" | "calm_sea" | "wave_inlet" | "free_stream" | "mass_flow_inlet" | "volume_flow_inlet" | "total_pressure_inlet" | "outflow"), _) => t,
        _ => "other",
    };
    BOUNDARY_TYPES.iter().find(|t| t.key == key).unwrap_or(&BOUNDARY_TYPES[BOUNDARY_TYPES.len() - 1])
}

/// A boundary kind of type `key` for a new boundary of region `region`, as `boundary.add` takes
/// it, with starting values that make sense for the case (the speed the flow already comes in
/// with, the water level of its calm water, a free-stream speed): [`Setup::starting_kind`], as
/// `boundary.type` takes them for a boundary changed to that type.
pub fn boundary_kind(key: &str, s: &Setup, region: &str) -> Option<Value> {
    let ty = fluidcraft_case::setup::BoundaryType::from_id(key)?;
    let (k, _) = s.starting_kind(region, None, ty, None, None).ok()?;
    serde_json::to_value(k).ok()
}

// ------------------------------------------------------------------- several nodes at once

/// What object a tree path names, for what several selected nodes share
/// ([`crate::selection`]): an object of the case's lists, an object of the setup (with its
/// region), or something else, with its glossary word.
#[derive(Clone, Debug, PartialEq)]
pub enum Target {
    Case(Kind, String),
    Setup(SetupKind, String, Option<String>),
    Other(String),
}

/// The object at tree path `path`; `None` when nothing is there.
pub fn target(case: &Case, path: &str) -> Option<Target> {
    let node = resolve(case, path)?;
    Some(match node {
        Node::Obj(k, n) => Target::Case(k, n),
        Node::Setup(k, n, r) => Target::Setup(k, n, r),
        n => Target::Other(word_of(case, &n)),
    })
}

/// Commands that each act on their own object only, so that one for each selected node can run
/// as one step: a boundary's type or wave damping, a plot or a stopping criterion on a report.
/// (A list such as the reports a plot shows is set whole, from the case as it is: two of them
/// for one plot would undo each other.)
const SAFE: [&str; 4] = ["boundary.set", "boundary.type", "monitor.add", "stopping.add"];

/// The menu of several nodes selected together (tree paths `paths`): Rename is one at a time;
/// Duplicate, Copy, Delete and what applies to every one of them (a boundary's Type, Enable and
/// Disable of stopping criteria, Combine for boundaries of one region) act on them all, each as
/// one `case.batch` step; what one of them cannot do is greyed with its reason. One path: its
/// own menu. `None` when a path names nothing.
pub fn actions_of(case: &Case, paths: &[String], st: State) -> Option<Vec<NodeAction>> {
    let lists: Vec<Vec<NodeAction>> = paths.iter().map(|p| actions(case, p, st)).collect::<Option<_>>()?;
    match lists.as_slice() {
        [] => None,
        [one] => Some(one.clone()),
        _ => Some(selection(case, paths, &lists, st)),
    }
}

/// `t` with a small first letter, for an undo step's words ("type: Wall for 3 boundaries").
pub(crate) fn lower_first(t: &str) -> String {
    let mut c = t.chars();
    c.next().map(|f| f.to_lowercase().chain(c).collect()).unwrap_or_default()
}

/// The last segment of a tree path: the object's name.
fn name_in(path: &str) -> &str {
    path.trim_matches('/').rsplit('/').next().unwrap_or(path)
}

/// The step `a` runs, for `case.batch`.
fn step(a: &NodeAction) -> Option<Value> {
    Some(json!({"command": a.command.as_ref()?, "params": a.params.clone().unwrap_or(Value::Null)}))
}

/// One entry doing `steps` as one step (none: nothing to do, greyed with `why`).
fn batch(a: NodeAction, steps: Vec<Value>, label: String, why: Option<String>) -> NodeAction {
    match steps.as_slice() {
        _ if why.is_some() => a.unless(why),
        [] => a.unless(Some("Nothing to do".into())),
        [one] => {
            let (c, p) = (one["command"].as_str().unwrap_or_default().to_string(), one["params"].clone());
            a.run(&c, p)
        }
        _ => a.run("case.batch", json!({ "commands": steps, "label": label })),
    }
}

fn selection(case: &Case, paths: &[String], lists: &[Vec<NodeAction>], st: State) -> Vec<NodeAction> {
    let count = crate::selection::word(case, paths);
    // the reason of the first node that cannot do the entry of `role`
    let why = |role: Role| -> Option<String> {
        paths.iter().zip(lists).find_map(|(p, l)| match find(l, role) {
            None => Some(format!("{}: not for this kind of node", name_in(p))),
            Some(a) => a.why_not.as_ref().map(|w| format!("{}: {w}", name_in(p))),
        })
    };
    let steps = |role: Role| -> Vec<Value> { lists.iter().filter_map(|l| find(l, role)).filter_map(step).collect() };
    let mut v = vec![no_rename("Rename one at a time")];
    v.push(batch(NodeAction::new(Role::Duplicate, "Duplicate").key("Ctrl+D").hint("A copy of each, next to it"), steps(Role::Duplicate), format!("duplicate {count}"), why(Role::Duplicate)));
    v.push(match why(Role::Copy) {
        Some(w) => no_copy(w),
        None => NodeAction { params: Some(json!({ "paths": paths })), ..copy(&paths[0]) },
    });
    if let Some(p) = find(&lists[0], Role::Paste) {
        v.push(p.clone());
    }
    // Paste values onto each of them, as one step
    if lists.iter().all(|l| find(l, Role::PasteValues).is_some_and(|a| a.enabled)) {
        let kinds: Vec<Option<String>> = paths.iter().map(|p| crate::clipboard::item(case, p).ok().map(|i| i.kind)).collect();
        if kinds.iter().all(|k| k.is_some() && *k == kinds[0]) {
            let mut a = paste_values(&paths[0]);
            a.params = Some(json!({ "onto": paths }));
            v.push(a);
        }
    }
    v.push(batch(NodeAction::new(Role::Delete, "Delete").key("Del").hint("Ctrl+Z brings them back"), steps(Role::Delete), format!("delete {count}"), why(Role::Delete)));
    let targets: Vec<Option<Target>> = paths.iter().map(|p| target(case, p)).collect();
    // stopping criteria: switch on those that are off, or off those that are on
    let stops: Option<Vec<&str>> = targets.iter().map(|t| if let Some(Target::Case(Kind::Stop, n)) = t { Some(n.as_str()) } else { None }).collect();
    if let Some(names) = stops {
        for (label, on) in [("Enable", true), ("Disable", false)] {
            let todo: Vec<Value> = names
                .iter()
                .filter(|n| case.stopping.by_name(n).is_some_and(|c| c.enabled != on))
                .map(|n| json!({"command": "stopping.enable", "params": {"name": n, "enabled": on}}))
                .collect();
            let why = todo.is_empty().then(|| format!("They are all {} already", if on { "on" } else { "off" }));
            let hint = if on { "The run checks them again" } else { "The run no longer checks them" };
            v.push(batch(NodeAction::kind(label).hint(hint), todo, format!("switch {count} {}", if on { "on" } else { "off" }), why));
        }
    }
    // what each node's menu has under the same words, acting on that node alone
    for a in lists[0].iter().filter(|a| a.role == Role::Kind) {
        let same: Option<Vec<&NodeAction>> = lists.iter().map(|l| l.iter().find(|b| b.role == Role::Kind && b.label == a.label)).collect();
        let Some(same) = same else { continue };
        let safe = |x: &NodeAction| x.command.as_deref().is_some_and(|c| SAFE.contains(&c));
        if a.items.is_empty() {
            if same.iter().all(|x| safe(x)) {
                let why = paths.iter().zip(&same).find_map(|(p, x)| x.why_not.as_ref().map(|w| format!("{}: {w}", name_in(p))));
                let label = format!("{} for {count}", lower_first(&a.label));
                v.push(batch(NodeAction { command: None, params: None, why_not: None, enabled: true, ..a.clone() }, same.iter().filter_map(|x| step(x)).collect(), label, why));
            }
            continue;
        }
        // a submenu: the choices every node has, each doing it to them all
        let items: Vec<NodeAction> = a
            .items
            .iter()
            .filter_map(|i| {
                let each: Vec<&NodeAction> = same.iter().map(|x| x.items.iter().find(|j| j.label == i.label)).collect::<Option<_>>()?;
                if !each.iter().all(|x| safe(x)) {
                    return None;
                }
                let why = paths.iter().zip(&each).find_map(|(p, x)| x.why_not.as_ref().map(|w| format!("{}: {w}", name_in(p))));
                let on = each.iter().all(|x| x.checked == Some(true));
                let label = format!("{}: {} for {count}", lower_first(&a.label), i.label);
                let mut b = batch(NodeAction { command: None, params: None, why_not: None, enabled: true, ..i.clone() }, each.iter().filter_map(|x| step(x)).collect(), label, why);
                b.checked = i.checked.map(|_| on);
                Some(b)
            })
            .collect();
        if !items.is_empty() {
            let why = paths.iter().zip(&same).find_map(|(p, x)| x.why_not.as_ref().map(|w| format!("{}: {w}", name_in(p))));
            v.push(NodeAction { items, why_not: None, enabled: true, ..a.clone() }.unless(why));
        }
    }
    // boundaries of one region: one takes the others' surfaces
    let bounds: Option<Vec<(&str, &str)>> = targets
        .iter()
        .map(|t| match t {
            Some(Target::Setup(SetupKind::Boundary, n, Some(r))) => Some((r.as_str(), n.as_str())),
            _ => None,
        })
        .collect();
    if let Some(b) = bounds.filter(|b| b.iter().all(|(r, _)| *r == b[0].0)) {
        let names: Vec<&str> = b.iter().map(|(_, n)| *n).collect();
        v.push(
            NodeAction::kind("Combine")
                .run("boundary.merge", json!({"region": b[0].0, "names": names}))
                .hint(format!("\"{}\" keeps its settings and takes the surfaces of the others, which go", names[0]))
                .locked(st.busy),
        );
        // Copy conditions from: the boundary picked gives the others its type and values (one
        // of them, or another boundary of their region)
        let region = b[0].0;
        let from: Vec<NodeAction> = case
            .setup
            .regions
            .by_name(region)
            .map(|r| r.boundaries.iter().map(|x| x.name.as_str()).collect::<Vec<_>>())
            .unwrap_or_default()
            .into_iter()
            .map(|f| {
                let to: Vec<&str> = names.iter().copied().filter(|n| *n != f).collect();
                NodeAction::kind(f).run("boundary.copy_conditions", json!({"region": region, "from": f, "to": to}))
            })
            .collect();
        v.push(NodeAction::kind("Copy conditions from").items(from).hint("Give them the type and values of the boundary you pick; they keep their names and surfaces").locked(st.busy));
    }
    // parts: Assign to region… with them all picked
    let parts: Option<Vec<&str>> = targets
        .iter()
        .map(|t| match t {
            Some(Target::Setup(SetupKind::Part, n, _)) => Some(n.as_str()),
            _ => None,
        })
        .collect();
    if let Some(parts) = parts {
        let a = assign_parts(&case.setup, Some(parts[0]), st.busy);
        v.push(NodeAction { params: Some(json!({ "parts": parts })), ..a });
    }
    // what they are: one word when they are of one kind, else a selection
    let words: Vec<Option<&NodeAction>> = lists.iter().map(|l| find(l, Role::Help)).collect();
    let term = |a: &Option<&NodeAction>| a.and_then(|a| a.params.as_ref()).map(|p| p["term"].clone());
    v.push(if words.iter().all(|w| term(w) == term(&words[0])) { words[0].cloned().unwrap_or_else(|| help("Selection")) } else { help("Selection") });
    v
}
