// SPDX-License-Identifier: AGPL-3.0-or-later
//! Finding your way in the simulation tree. The filter line above it (Ctrl+F, Edit > Find in the
//! tree) keeps the nodes that hold every word typed, with the folders and nodes they are in:
//! first in what the tree shows of them ("inlet" finds the Inlet and every boundary that is an
//! inlet); when nothing shows those words, in what they are: their folder, their kind, the
//! glossary's other words for it and what STAR-CCM+ and Fluent call it ("velocity inlet" finds
//! the Inlet). Its chips keep the nodes with a problem (a red or yellow dot), those holding a
//! value you set instead of FluidCraft's automatic one or a template's object you changed
//! (`value.list`), and those changed since the case was last saved or opened (`version.diff`);
//! words and chips together keep only what passes all of them. The filter changes what the tree
//! shows and nothing else: no command, nothing to undo.
//!
//! Once a click in the tree gives it the keyboard, the keys move through it: Up and Down to the
//! node above or below, Home and End to the first and the last, Right opens a node (then goes to
//! its first child), Left closes it (then goes to the node it is in), Ctrl+Right and Ctrl+Left
//! open or close it with everything below it, and a typed letter goes to the next node whose
//! name starts with it (letters typed quickly one after another spell the start of a name).
//!
//! The tree records each node it draws in a [`Pass`], with the header its children are under,
//! so the keys move through what is on screen.

use crate::setuptree::{self, SetupNode};
use crate::tree::NodeId;
use eframe::egui;
use fluidcraft::case::{Case, CaseIssue, Kind, Logic, Severity};
use fluidcraft_api::{glossary, Session};
use std::collections::{HashMap, HashSet};

/// The filter line's widget id (Ctrl+F gives it the keyboard).
const LINE: &str = "tree filter line";
/// A letter typed within this many seconds of the one before adds to the name typed.
const TYPE_AHEAD: f64 = 1.0;
/// While the case changes (a number dragged), the chips that read the whole case look again at
/// most this often, s.
const RECHECK: f64 = 0.5;

// ------------------------------------------------------------------ the nodes and what finds them

/// A node of the tree, as the filter and the search (Ctrl+K) find it.
pub struct Found {
    pub node: NodeId,
    /// The folders it is in ("Regions > Boundaries", "Tools > Parameters").
    pub folder: &'static str,
    /// What the tree shows of it, lower case: its name, what is beside it ("inlet  (inlet)") and
    /// the folders it is in.
    pub shown: String,
    /// What else finds it, lower case: its kind, the glossary's other words for its kind and its
    /// name, what STAR-CCM+ and Fluent call them, and what its tooltip says (a report's kind).
    pub keys: String,
}

impl Found {
    /// Whether the tree shows every word of `words` (lower case) for it.
    fn shows(&self, words: &[String]) -> bool {
        words.iter().all(|w| self.shown.contains(w.as_str()))
    }

    /// Whether every word is in what the tree shows of it or in its other names.
    fn holds(&self, words: &[String]) -> bool {
        let hay = format!("{} {}", self.shown, self.keys);
        words.iter().all(|w| hay.contains(w.as_str()))
    }
}

/// The words a glossary entry is found by: its word, its other words, its STAR-CCM+ and Fluent
/// names.
fn words_of(t: &glossary::Term) -> String {
    format!("{} {} {} {}", t.term, t.also.join(" "), t.star_ccm, t.fluent).to_lowercase()
}

/// Every node of the tree the case has, with what finds it.
pub fn tree_nodes(case: &Case, has_part: bool) -> Vec<Found> {
    let mut v = vec![];
    let mut push = |node: NodeId, top: &'static str, keys: String| {
        let folder = folders(&node, top);
        let (beside, more) = beside(case, &node);
        // the glossary's entry for its name too (a report named "Drag coefficient")
        let named = glossary::lookup(&node.label()).map(words_of).unwrap_or_default();
        // the wind tunnel's one part shows as its file
        let label = if node == NodeId::Part { String::new() } else { node.label() };
        // an object is found by the group it is in too
        let group = match &node {
            NodeId::Obj(k, n) => fluidcraft_api::groups::folder_of(*k).and_then(|f| fluidcraft_api::groups::group_of(case, f, n)),
            NodeId::Setup(SetupNode::Boundary(r, b)) => fluidcraft_api::groups::group_of(case, &format!("regions/{r}/boundaries"), b),
            _ => None,
        };
        let beside = if let Some(g) = group { format!("{beside} {g}") } else { beside };
        let shown = format!("{label} {beside} {folder}").to_lowercase();
        v.push(Found { node, folder, shown, keys: format!("{keys} {named} {}", more.to_lowercase()) });
    };
    // the setup's objects, found by their kind too ("calm sea", "dfbi"); a wind tunnel's
    // material, physics, region and boundaries are the setup's
    for (n, folder, keys) in setuptree::palette_nodes(case) {
        // a tunnel made of parts has its parts as the tunnel's (below), not as setup parts
        if n.exists(case) {
            push(n, folder, keys);
        }
    }
    let mut add = |node: NodeId, folder: &'static str| {
        let keys = crate::help::node_term(&node, case).map(words_of).unwrap_or_default();
        push(node, folder, keys);
    };
    // a tunnel made of parts, in either tree
    for p in &case.tunnel.parts {
        add(NodeId::TunnelPart(p.name.clone()), "Geometry > Parts");
    }
    // the surfaces of the parts, in a folder under each
    let surface_parts: Vec<String> = if case.tunnel.parts.is_empty() && !setuptree::is_setup_case(case) && has_part {
        vec![fluidcraft_api::commands::stl_part_name_of(case)]
    } else {
        case.tunnel.parts.iter().map(|p| p.name.clone()).collect()
    };
    for p in &surface_parts {
        for s in fluidcraft_api::nodeactions::part_surfaces(case, p).unwrap_or_default() {
            add(NodeId::PartSurface(p.clone(), s), "Geometry > Parts");
        }
    }
    // a wind tunnel's one part
    if !setuptree::is_setup_case(case) && case.tunnel.parts.is_empty() && has_part {
        add(NodeId::Part, "Geometry > Parts");
    }
    add(NodeId::Solver, "Solvers");
    for p in case.solver_parts() {
        add(NodeId::SolverPart(p), "Solvers");
    }
    for m in case.meshes.iter() {
        add(NodeId::obj(Kind::Mesh, &m.name), "Meshes");
        for c in crate::tree::surface_controls_of(case, &m.name).unwrap_or_default() {
            add(NodeId::MeshControl(m.name.clone(), c.name.clone()), "Meshes");
        }
        for z in crate::tree::zones_of(case, &m.name).unwrap_or_default() {
            add(NodeId::MeshZone(m.name.clone(), z.name.clone()), "Meshes");
        }
    }
    for c in case.stopping.iter() {
        add(NodeId::obj(Kind::Stop, &c.name), "Stopping criteria");
    }
    for r in case.reports.iter() {
        add(NodeId::obj(Kind::Report, &r.name), "Reports");
    }
    for m in case.monitors.iter() {
        add(NodeId::obj(Kind::Monitor, &m.name), "Plots");
    }
    for f in case.field_functions.iter() {
        add(NodeId::obj(Kind::FieldFunction, &f.name), "Field functions");
    }
    for p in case.derived_parts.iter() {
        add(NodeId::obj(Kind::DerivedPart, &p.name), "Derived parts");
    }
    for s in case.scenes.iter() {
        add(NodeId::obj(Kind::Scene, &s.name), "Scenes");
        for i in 0..crate::tree::field_scene_of(case, &s.name).map_or(0, |f| f.displayers.len()) {
            add(NodeId::Displayer(s.name.clone(), i), "Scenes");
        }
    }
    for p in case.parameters.iter() {
        add(NodeId::obj(Kind::Parameter, &p.name), "Tools > Parameters");
    }
    // the group folders of the folders that have them
    let mut folders: Vec<(String, &'static str)> =
        [("stopping", "Stopping criteria"), ("reports", "Reports"), ("plots", "Plots"), ("derived_parts", "Derived parts"), ("scenes", "Scenes")].map(|(f, t)| (f.to_string(), t)).into();
    folders.extend(case.setup.regions.iter().map(|r| (format!("regions/{}/boundaries", r.name), "Regions > Boundaries")));
    for (f, top) in folders {
        for g in fluidcraft_api::groups::groups(case, &f) {
            add(NodeId::Group(f.clone(), g), top);
        }
    }
    for t in case.tables.iter() {
        add(NodeId::obj(Kind::Table, &t.name), "Tools > Tables");
    }
    v
}

/// The folders a node is in, from the top one: the folder of its kind inside a top folder.
fn folders(n: &NodeId, top: &'static str) -> &'static str {
    use SetupNode as S;
    match n {
        NodeId::Setup(S::Part(_)) => "Geometry > Parts",
        NodeId::Setup(S::Boundary(..) | S::Damping(..)) => "Regions > Boundaries",
        NodeId::Setup(S::Zone(..)) => "Regions > Physics zones",
        NodeId::Setup(S::Periodic(..) | S::Interface(..)) => "Regions > Periodic pairs and interfaces",
        NodeId::Setup(S::AcousticSource(_)) => "Far-field noise > Source surfaces",
        NodeId::Setup(S::Receiver(_)) => "Far-field noise > Receivers",
        NodeId::PartSurface(..) => "Geometry > Part surfaces",
        NodeId::MeshControl(..) => "Meshes > Surface controls",
        NodeId::MeshZone(..) => "Meshes > Refinement zones",
        NodeId::Displayer(..) => "Scenes > Displayers",
        _ => top,
    }
}

/// What the tree shows beside a node's name or instead of it (a model's setting, the solver's
/// method, the wind tunnel's part file), and what else says what it is (in its tooltip).
fn beside(case: &Case, n: &NodeId) -> (String, String) {
    use SetupNode as S;
    let s = &case.setup;
    let shown = |x: Option<String>| (x.unwrap_or_default(), String::new());
    match n {
        NodeId::Setup(S::Material(m)) => shown(setuptree::materials(s).iter().any(|(x, built_in)| x == m && *built_in).then(|| "built-in".into())),
        NodeId::Setup(S::Model(c, m)) => shown(s.physics.by_name(c).map(|c| setuptree::model_row(case, c, *m))),
        NodeId::Setup(S::Boundary(r, b)) => {
            let t = setuptree::boundary(s, r, b).map(setuptree::boundary_type);
            (t.map(|t| t.word.to_string()).unwrap_or_default(), t.map(|t| t.label.to_string()).unwrap_or_default())
        }
        NodeId::Setup(S::Zone(r, z)) => shown(setuptree::zone(s, r, z).map(|z| z.model.label().to_string())),
        NodeId::Setup(S::Interface(..)) => shown(Some("interface".into())),
        NodeId::Setup(S::Solid(x)) => shown(s.solids.by_name(x).map(setuptree::solid_text)),
        NodeId::Setup(S::Body(b)) => shown(s.bodies.by_name(b).map(|b| if b.free() { "free to move" } else { "fixed" }.to_string())),
        NodeId::Setup(S::AcousticSource(x)) => {
            shown(s.acoustics.as_ref().and_then(|a| a.sources.iter().find(|y| &y.name == x)).map(|y| setuptree::noise::source_text(&y.shape).to_string()))
        }
        NodeId::Setup(S::Receiver(x)) => shown(s.acoustics.as_ref().and_then(|a| a.receivers.iter().find(|y| &y.name == x)).map(|y| setuptree::noise::receiver_text(&y.shape))),
        NodeId::Part => shown(case.tunnel.stl.file_stem().map(|f| f.to_string_lossy().into_owned())),
        NodeId::TunnelPart(p) => shown(case.tunnel.parts.iter().find(|x| &x.name == p).map(|x| crate::tree::part_word(&x.source).to_string())),
        // its numerics too (Solver > Numerics: "relaxation" finds it), when the run takes them
        NodeId::Solver => {
            use fluidcraft_case::numerics::{FvNumerics, FIELDS};
            let numerics = match case.numerics_refused() {
                None => std::iter::once("numerics").chain(FIELDS.iter().filter_map(|f| FvNumerics::label(f))).collect::<Vec<_>>().join(" "),
                Some(_) => String::new(),
            };
            (crate::tree::solver_label(&case.solver.method).into(), numerics)
        }
        NodeId::SolverPart(p) => {
            use fluidcraft_case::numerics::FvNumerics;
            (p.label().to_lowercase(), p.fields().iter().filter_map(|f| FvNumerics::label(f)).collect::<Vec<_>>().join(" "))
        }
        NodeId::Obj(Kind::Mesh, m) => match case.meshes.by_name(m) {
            Some(x) => (if case.solver.mesh == *m { "solver".to_string() } else { String::new() }, x.kind.describe().into()),
            None => Default::default(),
        },
        NodeId::Obj(Kind::Stop, c) => shown(case.stopping.by_name(c).map(|c| match (c.enabled, c.logic) {
            (false, _) => "off".to_string(),
            _ if c.kind.not_applicable(case.solver.method.run_kind()).is_some() => "not used".into(),
            (true, Logic::And) => "and".into(),
            _ => String::new(),
        })),
        NodeId::Obj(Kind::Report, r) => (String::new(), case.reports.by_name(r).map(|r| crate::tree::report_kind_label(&r.kind).to_string()).unwrap_or_default()),
        NodeId::Obj(Kind::Monitor, m) => (String::new(), case.monitors.by_name(m).filter(|m| m.residuals).map(|m| format!("residuals normalisation {}", m.normalisation.label())).unwrap_or_default()),
        NodeId::Obj(Kind::DerivedPart, p) => (String::new(), case.derived_parts.by_name(p).map(|p| p.shape.label().to_string()).unwrap_or_default()),
        NodeId::Obj(Kind::FieldFunction, f) => (String::new(), case.field_functions.by_name(f).map(|f| f.expression.clone()).unwrap_or_default()),
        NodeId::Obj(Kind::Table, t) => (String::new(), case.tables.by_name(t).map(crate::tables::describe).unwrap_or_default()),
        NodeId::Obj(Kind::Parameter, p) => {
            // its value, as the tree shows it; its expression in its tooltip
            let value = match case.parameter_values().get(p) {
                Some(Ok(q)) => format!("= {}", fluidcraft_case::params::format(*q)),
                _ => "= ?".into(),
            };
            (value, case.parameters.by_name(p).map(|p| format!("{} {}", p.expression, p.description)).unwrap_or_default())
        }
        _ => Default::default(),
    }
}

/// The node a node is drawn in, when it is in a node and not only in a folder: a boundary's
/// region, a model's physics, a body's launch and mooring lines, a surface control's mesh.
pub fn parent(n: &NodeId) -> Option<NodeId> {
    use SetupNode as S;
    let setup = |x: S| Some(NodeId::Setup(x));
    match n {
        NodeId::MeshControl(m, _) | NodeId::MeshZone(m, _) => Some(NodeId::obj(Kind::Mesh, m)),
        NodeId::PartSurface(p, _) => Some(NodeId::TunnelPart(p.clone())),
        NodeId::Displayer(s, _) => Some(NodeId::obj(Kind::Scene, s)),
        NodeId::Setup(S::Model(c, _)) => setup(S::Physics(c.clone())),
        NodeId::Setup(S::Boundary(r, _) | S::SeaMesh(r) | S::Zone(r, _) | S::Periodic(r, _) | S::Interface(r, _)) => setup(S::Region(r.clone())),
        NodeId::Setup(S::Damping(r, b)) => setup(S::Boundary(r.clone(), b.clone())),
        NodeId::Setup(S::Launch(b) | S::Mooring(b)) => setup(S::Body(b.clone())),
        _ => None,
    }
}

/// Whether tree path `p` is `top` or below it ("regions/Tunnel/Inlet" is below "regions").
fn at_or_below(p: &str, top: &str) -> bool {
    p.strip_prefix(top).is_some_and(|rest| rest.is_empty() || rest.starts_with('/'))
}

// ------------------------------------------------------------------ what the chips find

/// What a chip keeps: nodes, and the tree paths of what it found that is no node (a folder's
/// own problem, an object deleted since the last save), which show their folder.
#[derive(Clone, Default)]
struct Findings {
    nodes: HashSet<NodeId>,
    loose: Vec<String>,
}

/// The nodes at tree paths: a path below a node is the node's (a value of a boundary is the
/// boundary's); a folder's own path ("stopping") and a path where nothing is stay loose.
fn findings(case: &Case, paths: impl IntoIterator<Item = String>) -> Findings {
    let mut f = Findings::default();
    for p in paths {
        // far-field noise is a node and a folder; the others are only folders
        let node = if p.contains('/') || p == "acoustics" { setuptree::node_of(case, &p) } else { None };
        match node.filter(|n| n.exists(case)) {
            Some(n) => {
                f.nodes.insert(n);
            }
            None => f.loose.push(p),
        }
    }
    f
}

/// Set by you: the nodes holding a value you set instead of FluidCraft's automatic one, and the
/// objects a template made that you changed (`value.list` with `changed_only`).
fn set_by_you(s: &Session) -> Findings {
    use fluidcraft_api::values;
    let listed = values::list(&s.case.setup, true);
    let rows = listed["values"].as_array().into_iter().flatten().chain(listed["changed_from_template"].as_array().into_iter().flatten());
    // the domain sides, reference values and stopping criteria you set (no part read: the
    // reference values' numbers do not matter here, only whose they are; the flow-through time
    // as the tree has it, which a converged criterion's suggestion follows)
    let own: Vec<serde_json::Value> = values::solver_rows(&s.case, true).into_iter().chain(values::mesh_rows(&s.case, true)).chain(values::case_rows(&s.case, None, crate::tree::pass_time(), true)).collect();
    let paths: Vec<String> = rows.chain(own.iter()).filter_map(|r| Some(shown_at(r["node"].as_str()?, r["field"].as_str().unwrap_or_default()))).collect();
    findings(&s.case, paths)
}

/// The tree path of the node that shows setting `field` of the object at `node`: a physics'
/// Start from is under its Initial conditions.
fn shown_at(node: &str, field: &str) -> String {
    match node.strip_prefix("physics/") {
        Some(c) if field == "start" && !c.contains('/') => format!("{node}/initial"),
        _ => node.to_string(),
    }
}

/// Unsaved changes: the nodes changed since the case was last saved or opened (what
/// `version.diff` lists), and where objects were deleted.
fn unsaved(s: &Session) -> Findings {
    let mut now = s.case.clone();
    now.sync_setup();
    let paths: Vec<String> = fluidcraft_api::recovery::diff(&s.saved, &now).into_iter().filter_map(|c| tree_path(&c.path)).collect();
    findings(&s.case, paths)
}

/// The tree path of a change, from the path of the case file's setting it names: its object's
/// node, or the folder of what is gone. `setup/regions/Tunnel/boundaries/Inlet/velocity` is the
/// Inlet's (`regions/Tunnel/Inlet/velocity`), `monitors/Drag/reports` the plot's
/// (`plots/Drag`). None for what the tree has no node for (the parameter study, the tunnel's
/// settings that the setup and the solver repeat).
pub fn tree_path(change: &str) -> Option<String> {
    let (head, rest) = change.split_once('/').unwrap_or((change, ""));
    // the object's name, the first segment after its folder
    let object = |folder: &str, rest: &str| match rest.split('/').next().filter(|n| !n.is_empty()) {
        Some(n) => format!("{folder}/{n}"),
        None => folder.to_string(),
    };
    Some(match head {
        "setup" => {
            let (kind, inner) = rest.split_once('/').unwrap_or((rest, ""));
            match kind {
                "parts" => object("geometry", inner),
                // a boundary is in its region's folder by name
                "regions" => {
                    let mut seg: Vec<&str> = inner.split('/').collect();
                    if seg.get(1) == Some(&"boundaries") {
                        seg.remove(1);
                    }
                    format!("regions/{}", seg.join("/")).trim_end_matches('/').to_string()
                }
                // a physics' Start from shows under its Initial conditions
                "physics" => match inner.split_once('/') {
                    Some((c, f)) if f.split('/').next() == Some("start") => shown_at(&format!("physics/{c}"), "start"),
                    _ => rest.to_string(),
                },
                _ => rest.to_string(),
            }
        }
        "tunnel" => match rest.split_once('/') {
            Some(("parts", p)) => object("geometry/parts", p),
            // the wind tunnel's one part
            _ if rest == "stl" || rest == "scale" => "geometry".into(),
            _ => return None,
        },
        "solver" => "solvers/solver".into(),
        "meshes" => match (rest.split_once("/controls/surfaces/"), rest.split_once("/zones/")) {
            (Some((m, c)), _) => object(&format!("meshes/{m}/controls"), c),
            (None, Some((m, z))) => object(&format!("meshes/{m}/zones"), z),
            (None, None) => object("meshes", rest),
        },
        "monitors" => object("plots", rest),
        "scenes" => match rest.split_once("/displayers/") {
            Some((s, i)) => format!("scenes/{s}/displayers/{}", i.split('/').next().unwrap_or_default()),
            None => object(head, rest),
        },
        "stopping" | "reports" | "derived_parts" | "field_functions" | "parameters" | "tables" => object(head, rest),
        _ => return None,
    })
}

// ------------------------------------------------------------------ one drawing of the tree

/// What the filter shows: the nodes it keeps with the nodes they are in, and the tree paths of
/// those and of what the chips found that is no node, whose folders show too.
#[derive(Default)]
pub struct Shown {
    nodes: HashSet<NodeId>,
    paths: Vec<String>,
}

impl Shown {
    /// Show `n` and the nodes it is in.
    fn add(&mut self, n: &NodeId) {
        let mut at = Some(n.clone());
        while let Some(n) = at {
            at = parent(&n);
            if !self.nodes.contains(&n) {
                self.paths.push(n.path());
                self.nodes.insert(n);
            }
        }
    }

    pub fn is_empty(&self) -> bool {
        self.paths.is_empty()
    }
}

/// What one drawing of the tree is given and records: what the filter shows, the nodes drawn in
/// order and the headers drawn.
#[derive(Default)]
pub struct Pass {
    /// What the filter shows; None: the whole tree.
    pub shown: Option<Shown>,
    /// The nodes drawn, in order.
    pub rows: Vec<Row>,
    /// The headers drawn (folders, and nodes with children): their tree path and widget id.
    pub headers: Vec<(String, egui::Id)>,
}

/// A node drawn: what it is, its text, and the header its children are under (its tree path,
/// and whether it is open).
#[derive(Clone, Debug)]
pub struct Row {
    pub node: NodeId,
    pub text: String,
    pub fold: Option<(String, bool)>,
}

/// Open or close the header of tree path `path`, with `deep` every header below it too.
#[derive(Clone, Debug, PartialEq)]
pub struct Fold {
    pub path: String,
    pub open: bool,
    pub deep: bool,
}

impl Pass {
    /// Whether the filter is on: the headers then keep a state of their own, open at first, so
    /// the tree's own comes back as it was.
    pub fn filtering(&self) -> bool {
        self.shown.is_some()
    }

    /// Whether `n` shows (every node does without a filter).
    pub fn shows(&self, n: &NodeId) -> bool {
        self.shown.as_ref().is_none_or(|s| s.nodes.contains(n))
    }

    /// Whether the folder of tree path `path` shows: the filter shows something in it.
    pub fn covers(&self, path: &str) -> bool {
        self.shown.as_ref().is_none_or(|s| s.paths.iter().any(|p| at_or_below(p, path)))
    }

    /// Record a node drawn, with its text.
    pub fn drawn(&mut self, node: &NodeId, text: &str) {
        self.rows.push(Row { node: node.clone(), text: text.to_string(), fold: None });
    }

    /// Record a header drawn: the folder or node of tree path `path`, with its widget id.
    pub fn header(&mut self, path: &str, id: egui::Id) {
        self.headers.push((path.to_string(), id));
    }

    /// Record that `node`'s children are under the header of tree path `path`, open or not.
    pub fn folds(&mut self, node: &NodeId, path: &str, open: bool) {
        if let Some(r) = self.rows.iter_mut().rev().find(|r| &r.node == node) {
            r.fold = Some((path.to_string(), open));
        }
    }
}

// ------------------------------------------------------------------ the keys

/// A key of the tree.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Key {
    Up,
    Down,
    Home,
    End,
    Right,
    Left,
    /// Ctrl+Right: open the node and everything below it.
    AllRight,
    /// Ctrl+Left: close the node and everything below it.
    AllLeft,
}

/// What a key does in the tree.
#[derive(Debug, PartialEq)]
pub enum Nav {
    Select(NodeId),
    Fold(Fold),
    Nothing,
}

/// What `key` does with `selected` among the nodes drawn (`rows`, in order).
pub fn step(rows: &[Row], selected: &NodeId, key: Key) -> Nav {
    let pick = |i: usize| rows.get(i).map_or(Nav::Nothing, |r| Nav::Select(r.node.clone()));
    let up_to_parent = || match parent(selected) {
        Some(p) if rows.iter().any(|r| r.node == p) => Nav::Select(p),
        _ => Nav::Nothing,
    };
    let at = rows.iter().position(|r| &r.node == selected);
    let Some(i) = at else {
        // the selected node is not on screen: start at the top or the bottom
        return match key {
            Key::Down | Key::Home => pick(0),
            Key::Up | Key::End => rows.len().checked_sub(1).map_or(Nav::Nothing, pick),
            _ => Nav::Nothing,
        };
    };
    let fold = |open: bool, deep: bool| Nav::Fold(Fold { path: if deep { selected.path() } else { rows[i].fold.clone().map(|f| f.0).unwrap_or_default() }, open, deep });
    match (key, &rows[i].fold) {
        (Key::Up, _) => i.checked_sub(1).map_or(Nav::Nothing, pick),
        (Key::Down, _) => pick(i + 1),
        (Key::Home, _) => pick(0),
        (Key::End, _) => pick(rows.len() - 1),
        (Key::Right, Some((_, false))) => fold(true, false),
        // open: into its first child
        (Key::Right, Some((_, true))) => match rows.get(i + 1) {
            Some(r) if is_in(&r.node, selected) => Nav::Select(r.node.clone()),
            _ => Nav::Nothing,
        },
        (Key::Left, Some((_, true))) => fold(false, false),
        (Key::AllRight, Some(_)) => fold(true, true),
        (Key::AllLeft, Some(_)) => fold(false, true),
        (Key::Left | Key::AllLeft, _) => up_to_parent(),
        (Key::Right | Key::AllRight, None) => Nav::Nothing,
    }
}

/// Whether node `n` is in node `top` (its child, or a child's child).
fn is_in(n: &NodeId, top: &NodeId) -> bool {
    let mut at = parent(n);
    while let Some(p) = at {
        if &p == top {
            return true;
        }
        at = parent(&p);
    }
    false
}

/// The next node whose text starts with `start` (lower case): after `selected` with `after`,
/// else from it on; round to the top past the last.
pub fn starting_with(rows: &[Row], selected: &NodeId, start: &str, after: bool) -> Option<NodeId> {
    let n = rows.len();
    let from = rows.iter().position(|r| &r.node == selected).map_or(0, |i| if after { i + 1 } else { i });
    (0..n).map(|k| &rows[(from + k) % n]).find(|r| r.text.trim_start().to_lowercase().starts_with(start)).map(|r| r.node.clone())
}

// ------------------------------------------------------------------ the filter line and its chips

/// The filter line and its chips, and where the tree's keys go (Studio keeps one).
#[derive(Default)]
pub struct TreeFilter {
    /// The words typed.
    pub text: String,
    /// Only nodes with a problem.
    pub problems: bool,
    /// Only nodes holding a value you set.
    pub mine: bool,
    /// Only nodes changed since the last save.
    pub changed: bool,
    /// Give the line the keyboard at the next frame.
    focus: bool,
    /// The line handed the keyboard to the tree: pick the first node it shows.
    to_tree: bool,
    /// The keys go to the tree: the last click was in it.
    keys: bool,
    /// The tree's panel at the last frame (a letter goes to the tree while the mouse is over it:
    /// the 3D view takes F for itself).
    panel: Option<egui::Rect>,
    /// A node picked elsewhere while the filter hid it: shown until the filter changes.
    pinned: Option<NodeId>,
    /// What the filter was at the last drawing.
    last: (String, bool, bool, bool),
    /// The letters typed to go to a node, and when the last came.
    typed: (String, f64),
    watch: Watch,
    nodes: Option<(u64, bool, Vec<Found>)>,
    mine_found: Option<Cached>,
    changed_found: Option<Cached>,
    /// Every header drawn so far: its tree path, and whether it was drawn with the filter on
    /// (whose headers keep a state of their own).
    known: HashMap<egui::Id, (String, bool)>,
    /// What the tree shows and records at its next drawing.
    pub pass: Pass,
}

/// Notices a change of the case or of its saved state, by comparing with copies.
#[derive(Default)]
struct Watch {
    case: Option<Case>,
    saved: Option<Case>,
    version: u64,
}

impl Watch {
    /// A number that changes whenever the case or its saved state does.
    fn see(&mut self, case: &Case, saved: &Case) -> u64 {
        if self.case.as_ref() != Some(case) || self.saved.as_ref() != Some(saved) {
            self.case = Some(case.clone());
            self.saved = Some(saved.clone());
            self.version += 1;
        }
        self.version
    }
}

/// What a chip found, for one version of the case, and when it looked.
struct Cached {
    version: u64,
    at: f64,
    found: Findings,
}

/// What a chip finds in version `version`: looked for again when the case changed, at most every
/// [`RECHECK`] seconds.
fn cached<'a>(c: &'a mut Option<Cached>, version: u64, now: f64, ctx: &egui::Context, find: impl FnOnce() -> Findings) -> &'a Findings {
    if c.as_ref().is_some_and(|x| x.version != version && now - x.at >= RECHECK) {
        *c = None;
    }
    let x = c.get_or_insert_with(|| Cached { version, at: now, found: find() });
    if x.version != version {
        // the case keeps changing: the last look stays a moment longer
        ctx.request_repaint_after(std::time::Duration::from_secs_f64(RECHECK));
    }
    &x.found
}

/// F1 over the filter explains it.
fn explain(r: &egui::Response) {
    if let Some(t) = fluidcraft_api::glossary::lookup("Filter") {
        crate::help::about(r, t);
    }
}

/// A chip: on or off, saying on hover what it keeps.
fn chip(ui: &mut egui::Ui, on: &mut bool, text: &str, tip: &str) {
    let r = ui.add(egui::Button::new(text).selected(*on).small().corner_radius(8.0)).on_hover_text(tip);
    explain(&r);
    if r.clicked() {
        *on = !*on;
    }
}

impl TreeFilter {
    /// Whether words or a chip filter the tree.
    pub fn active(&self) -> bool {
        !self.text.trim().is_empty() || self.problems || self.mine || self.changed
    }

    /// Show the whole tree again.
    pub fn clear(&mut self) {
        self.text.clear();
        (self.problems, self.mine, self.changed) = (false, false, false);
    }

    /// Ctrl+F: the keyboard to the filter line, with what is in it selected.
    pub fn find(&mut self) {
        self.focus = true;
    }

    /// The filter line and its chips, above the tree; returns where they are.
    pub fn bar(&mut self, ui: &mut egui::Ui) -> egui::Rect {
        let id = egui::Id::unique(LINE);
        ui.vertical(|ui| {
            ui.horizontal(|ui| {
                let on = self.active();
                // the clear button and the space before it come out of the line's width: with too
                // little left for them the row is wider than the panel, and the panel grows a bit
                // on every frame up to its largest size
                let clear_button = ui.spacing().item_spacing.x + 2.0 * ui.spacing().button_padding.x + 16.0;
                let width = (ui.available_width() - if on { clear_button } else { 0.0 }).max(60.0);
                let line = egui::TextEdit::singleline(&mut self.text).id(id).hint_text("Filter the tree (Ctrl+F)").desired_width(width);
                let r = ui.add(line).on_hover_text(
                    "Show only the nodes with these words, with what they are in: in their name or what is beside it, else in their kind, its other names or what STAR-CCM+ and Fluent call it (\"velocity inlet\" finds the inlet). Enter goes to the tree, Esc clears the words. F1 says more.",
                );
                explain(&r);
                if std::mem::take(&mut self.focus) {
                    r.request_focus();
                    // what is there is selected, so typing replaces it
                    if let Some(mut s) = egui::text_edit::TextEditState::load(ui.ctx(), id) {
                        s.cursor.set_char_range(Some(egui::text::CCursorRange::select_all_str(&self.text)));
                        s.store(ui.ctx(), id);
                    }
                }
                let (enter, esc, down) = ui.input(|i| (i.key_pressed(egui::Key::Enter), i.key_pressed(egui::Key::Escape), i.key_pressed(egui::Key::ArrowDown)));
                if r.lost_focus() && esc {
                    self.text.clear();
                    self.keys = true;
                } else if (r.lost_focus() && enter) || (r.has_focus() && down) {
                    r.surrender_focus();
                    self.to_tree = true;
                    self.keys = true;
                }
                if on && ui.small_button("×").on_hover_text("Clear the filter: show the whole tree").clicked() {
                    self.clear();
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                chip(ui, &mut self.problems, "Problems", "Only the nodes with a red or yellow dot: what stops a run, or is worth a look");
                chip(ui, &mut self.mine, "Set by you", "Only the nodes with a value you set instead of FluidCraft's automatic one, and the template's objects you changed");
                chip(ui, &mut self.changed, "Unsaved changes", "Only the nodes changed since the case was last saved or opened, and the folders of what was deleted");
            });
        })
        .response
        .rect
    }

    /// Before the tree is drawn: what it is to show. `issues` colour its dots; `reveal` says
    /// `selected` was picked elsewhere, and it shows even when the filter would hide it.
    pub fn prepare(&mut self, ctx: &egui::Context, s: &Session, issues: &[CaseIssue], has_part: bool, selected: &NodeId, reveal: bool) {
        let now = ctx.input(|i| i.time);
        let key = (self.text.trim().to_lowercase(), self.problems, self.mine, self.changed);
        self.pass.rows.clear();
        self.pass.headers.clear();
        if key != self.last {
            self.pinned = None;
            self.last = key.clone();
            // what the new filter shows is open
            self.set_open(ctx, true, |_| true, true);
        }
        if !self.active() {
            self.pass.shown = None;
            return;
        }
        let version = self.watch.see(&s.case, &s.saved);
        if self.nodes.as_ref().is_none_or(|(v, p, _)| *v != version || *p != has_part) {
            self.nodes = Some((version, has_part, tree_nodes(&s.case, has_part)));
        }
        let mine = if self.mine { Some(cached(&mut self.mine_found, version, now, ctx, || set_by_you(s))) } else { None };
        let changed = if self.changed { Some(cached(&mut self.changed_found, version, now, ctx, || unsaved(s))) } else { None };
        let all: &[Found] = self.nodes.as_ref().map_or(&[], |(_, _, v)| v);
        // what the chips keep, then the words: in what the tree shows, else in other names
        let kept: Vec<&Found> = all
            .iter()
            .filter(|f| !self.problems || crate::tree::node_status(issues, &f.node) != Severity::Info)
            .filter(|f| mine.is_none_or(|m| m.nodes.contains(&f.node)))
            .filter(|f| changed.is_none_or(|c| c.nodes.contains(&f.node)))
            .collect();
        let words: Vec<String> = key.0.split_whitespace().map(str::to_string).collect();
        let on_screen: Vec<&Found> = kept.iter().copied().filter(|f| f.shows(&words)).collect();
        let found = if on_screen.is_empty() { kept.into_iter().filter(|f| f.holds(&words)).collect() } else { on_screen };
        let mut shown = Shown::default();
        found.iter().for_each(|f| shown.add(&f.node));
        // a node picked elsewhere (the search, the 3D view) shows until the filter changes
        if reveal && !shown.nodes.contains(selected) && selected.exists(&s.case) {
            self.pinned = Some(selected.clone());
        }
        if let Some(p) = self.pinned.as_ref().filter(|p| p.exists(&s.case)) {
            shown.add(p);
        }
        // one chip and no words: the folders of what it found that is no node show too
        if words.is_empty() && [self.problems, self.mine, self.changed].iter().filter(|x| **x).count() == 1 {
            let loose: Vec<String> = match (mine, changed) {
                (Some(m), _) => m.loose.clone(),
                (_, Some(c)) => c.loose.clone(),
                _ => issues.iter().filter(|i| i.severity != Severity::Info).map(|i| i.node.0.clone()).collect(),
            };
            shown.paths.extend(loose);
        }
        self.pass.shown = Some(shown);
    }

    /// After the tree is drawn: where it is (`area`, with the filter line) and its panel, and
    /// whether a click gave it the keyboard or took it away.
    pub fn track(&mut self, ctx: &egui::Context, area: egui::Rect, panel: egui::Rect) {
        self.panel = Some(panel);
        let filtering = self.pass.filtering();
        for (path, id) in self.pass.headers.drain(..) {
            self.known.insert(id, (path, filtering));
        }
        if let Some(p) = ctx.input(|i| i.pointer.any_pressed().then(|| i.pointer.interact_pos()).flatten()) {
            self.keys = area.contains(p);
        }
    }

    /// Open or close the headers drawn so far whose tree path `which` takes, of the tree with the
    /// filter on (`filtered`) or of the tree without it.
    fn set_open(&self, ctx: &egui::Context, open: bool, which: impl Fn(&str) -> bool, filtered: bool) {
        for (id, _) in self.known.iter().filter(|(_, (path, f))| *f == filtered && which(path)) {
            let mut s = egui::collapsing_header::CollapsingState::load_with_default_open(ctx, *id, open);
            s.set_open(open);
            s.store(ctx);
        }
    }

    /// Open the folders and nodes that hold `node`, so it shows in the tree: it was picked
    /// elsewhere (a 3D view). A boundary is in its region's Boundaries folder.
    pub fn open_to(&self, ctx: &egui::Context, node: &NodeId) {
        let path = node.path();
        let mut holders: Vec<&str> = path.match_indices('/').map(|(i, _)| &path[..i]).collect();
        let boundaries = match node {
            NodeId::Setup(SetupNode::Boundary(r, _) | SetupNode::Damping(r, _)) => Some(format!("regions/{r}/boundaries")),
            _ => None,
        };
        holders.extend(boundaries.as_deref());
        self.set_open(ctx, true, |p| holders.contains(&p), self.pass.filtering());
    }

    /// What the keys asked: open or close the header of a node, or everything below it too, in
    /// the tree as it shows now.
    pub fn fold(&mut self, ctx: &egui::Context, f: &Fold) {
        let filtered = self.pass.filtering();
        self.set_open(ctx, f.open, |p| p == f.path || (f.deep && at_or_below(p, &f.path)), filtered);
    }

    /// Whether the keys go to the tree; for a typed `letter` only while the mouse is over its
    /// panel too.
    pub fn has_keys(&self, ctx: &egui::Context, letter: bool) -> bool {
        self.keys && (!letter || ctx.input(|i| i.pointer.hover_pos()).is_none_or(|p| self.panel.is_none_or(|r| r.contains(p))))
    }

    /// When the filter line has just handed the keyboard to the tree: the first node it shows,
    /// unless the selected node shows.
    pub fn take_first(&mut self, selected: &NodeId) -> Option<NodeId> {
        if !std::mem::take(&mut self.to_tree) || self.pass.rows.iter().any(|r| &r.node == selected) {
            return None;
        }
        self.pass.rows.first().map(|r| r.node.clone())
    }

    /// A letter typed in the tree at time `now`: the node to go to. Letters typed quickly one
    /// after another spell the start of a name; the same letter again goes to the next node
    /// starting with it.
    pub fn type_ahead(&mut self, c: char, now: f64, selected: &NodeId) -> Option<NodeId> {
        if now - self.typed.1 > TYPE_AHEAD {
            self.typed.0.clear();
        }
        self.typed.1 = now;
        self.typed.0.extend(c.to_lowercase());
        let first: String = self.typed.0.chars().take(1).collect();
        let same = self.typed.0.chars().all(|x| first.starts_with(x));
        let (start, after) = if same { (first, true) } else { (self.typed.0.clone(), false) };
        starting_with(&self.pass.rows, selected, &start, after)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::TreeState;
    use fluidcraft_api::execute;
    use serde_json::json;

    /// One drawing of the tree of session `s` with filter `f` on `ctx`, a second after the one
    /// before (so what opens or closes has done so): the texts it paints.
    fn draw(ctx: &egui::Context, s: &Session, f: &mut TreeFilter, issues: &[CaseIssue], selected: &NodeId) -> Vec<String> {
        draw_at(ctx, s, f, issues, selected).into_iter().map(|(t, _)| t).collect()
    }

    /// [`draw`]: the texts with where their middle is, down the tree.
    fn draw_at(ctx: &egui::Context, s: &Session, f: &mut TreeFilter, issues: &[CaseIssue], selected: &NodeId) -> Vec<(String, f32)> {
        fn walk(s: &egui::Shape, out: &mut Vec<(String, f32)>) {
            match s {
                egui::Shape::Text(t) => out.push((t.galley.text().to_string(), t.pos.y + t.galley.size().y / 2.0)),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        f.prepare(ctx, s, issues, true, selected, false);
        let badges = Default::default();
        let mut renaming = None;
        let time = ctx.input(|i| i.time) + 1.0;
        let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 3000.0))), time: Some(time), ..Default::default() };
        let mut out = ctx.run_ui(input, |ui| {
            let mut st = TreeState { selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy: false, reveal: false, issues, meshes: &badges, pass: Some(&mut f.pass) };
            assert!(crate::tree::tree(ui, &s.case, &mut st).is_empty(), "drawing asked for nothing");
        });
        // the headers it drew, for the keys
        f.track(ctx, egui::Rect::NOTHING, egui::Rect::NOTHING);
        let mut text = vec![];
        std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
        out.drop_without_applying_deltas();
        text
    }

    /// The texts the tree paints once laid out (the second drawing).
    fn painted(s: &Session, f: &mut TreeFilter, issues: &[CaseIssue]) -> Vec<String> {
        let ctx = egui::Context::default();
        draw(&ctx, s, f, issues, &NodeId::Solver);
        draw(&ctx, s, f, issues, &NodeId::Solver)
    }

    fn has(t: &[String], x: &str) -> bool {
        t.iter().any(|s| s == x)
    }

    /// Words find a node by what the tree shows of it, else by its kind's other names and what
    /// STAR-CCM+ and Fluent call it; it shows with the folders and nodes it is in, and nothing
    /// else does.
    #[test]
    fn words_keep_the_nodes_that_hold_them_with_what_they_are_in() {
        let s = Session::default();
        let issues = s.case.issues();
        let mut f = TreeFilter { text: "velocity inlet".into(), ..Default::default() };
        let t = painted(&s, &mut f, &issues);
        for x in ["Regions", "Tunnel", "Boundaries", "Inlet  (inlet)"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
        for x in ["Outlet  (outlet)", "Tunnel sides  (slip wall)", "Reports", "Meshes", "Physics", "Drag coefficient"] {
            assert!(!has(&t, x), "{x} in {t:?}");
        }
        // what the tree shows comes first: "coefficient" keeps the coefficients, not every
        // report (whose kind's other words have "force coefficient")
        f.text = "coefficient".into();
        let t = painted(&s, &mut f, &issues);
        assert!(has(&t, "Reports") && has(&t, "Drag coefficient") && !has(&t, "Drag force"), "{t:?}");
        // nothing shows the words: what the nodes are finds them (Fluent's "report plot" is a
        // plot)
        f.text = "report plot".into();
        let t = painted(&s, &mut f, &issues);
        assert!(s.case.monitors.iter().all(|m| has(&t, &m.name)) && !has(&t, "Reports"), "{t:?}");
        // a field function by its expression, which its tooltip shows
        let mut with = Session::default();
        let function = serde_json::to_value(fluidcraft_case::scene::FieldFunction::new("Speed ratio", "mag($Velocity) / 20")).unwrap();
        execute(&mut with, "field_function.add", json!({ "function": function })).unwrap();
        f.text = "mag($velocity)".into();
        let t = painted(&with, &mut f, &with.case.issues());
        assert!(has(&t, "Field functions") && has(&t, "Speed ratio") && !has(&t, "Reports"), "{t:?}");
        // a folder's name keeps what is in it
        f.text = "stopping".into();
        let t = painted(&s, &mut f, &issues);
        assert!(s.case.stopping.iter().all(|c| t.iter().any(|x| x.starts_with(c.name.as_str()))), "{t:?}");
        assert!(!has(&t, "Regions"), "{t:?}");
        // nothing found: the tree says so
        f.text = "zzzz".into();
        let t = painted(&s, &mut f, &issues);
        assert!(t.iter().any(|x| x.starts_with("Nothing in the tree")), "{t:?}");
        // a node picked elsewhere (the search, the 3D view) shows until the filter changes
        let ctx = egui::Context::default();
        let report = NodeId::obj(Kind::Report, "Drag coefficient");
        f.text = "velocity inlet".into();
        f.prepare(&ctx, &s, &issues, true, &report, false);
        assert!(!f.pass.shows(&report));
        f.prepare(&ctx, &s, &issues, true, &report, true);
        assert!(f.pass.shows(&report) && f.pass.covers("reports"));
        f.prepare(&ctx, &s, &issues, true, &report, false);
        assert!(f.pass.shows(&report), "still");
        f.text = "inlet".into();
        f.prepare(&ctx, &s, &issues, true, &report, false);
        assert!(!f.pass.shows(&report), "until the filter changes");
        // off: the whole tree
        f.clear();
        f.prepare(&ctx, &s, &issues, true, &report, false);
        assert!(!f.pass.filtering() && f.pass.shows(&report) && f.pass.covers("anything"));
    }

    /// What the filter hides takes no room: the rows it keeps stand as close as in the whole tree.
    #[test]
    fn what_the_filter_hides_leaves_no_gap() {
        let s = Session::default();
        let issues = s.case.issues();
        // the reports with a value after their names, as after a run
        let value = crate::answer::Value { text: "1.2".into(), tip: "From run 1.".into(), unsettled: false };
        crate::tree::set_values(s.case.reports.iter().map(|r| (r.name.clone(), value.clone())).collect());
        let widest = |text: &str| {
            let mut f = TreeFilter { text: text.into(), ..Default::default() };
            let ctx = egui::Context::default();
            draw_at(&ctx, &s, &mut f, &issues, &NodeId::Solver);
            let mut at: Vec<f32> = draw_at(&ctx, &s, &mut f, &issues, &NodeId::Solver).into_iter().map(|(_, y)| y).collect();
            at.sort_by(f32::total_cmp);
            assert!(at.len() > 1, "{text}: {at:?}");
            at.windows(2).map(|w| w[1] - w[0]).fold(0.0, f32::max)
        };
        let whole = widest("");
        // the last of each folder, below all that is hidden in it
        for kept in [
            &s.case.reports.iter().last().unwrap().name,
            &s.case.monitors.iter().last().unwrap().name,
            &s.case.scenes.iter().last().unwrap().name,
            &s.case.meshes.iter().last().unwrap().name,
            &s.case.stopping.iter().last().unwrap().name,
        ] {
            assert!(widest(kept) <= whole + 0.5, "{kept}: a gap of {} where the whole tree has {whole}", widest(kept));
        }
        crate::tree::set_values(Default::default());
    }

    /// The Problems chip keeps the nodes with a red or yellow dot, and the folders with a
    /// problem of their own.
    #[test]
    fn problems_keep_the_nodes_with_a_red_or_yellow_dot() {
        let s = Session::default();
        let issues = vec![
            CaseIssue::new(Severity::Warning, "reports/Drag coefficient", "a look"),
            CaseIssue::new(Severity::Error, "regions/Tunnel/Outlet", "stops a run"),
            CaseIssue::new(Severity::Error, "stopping", "the folder's own"),
            CaseIssue::new(Severity::Info, "materials/Air", "only a tip"),
        ];
        let mut f = TreeFilter { problems: true, ..Default::default() };
        let t = painted(&s, &mut f, &issues);
        for x in ["Reports", "Drag coefficient", "Regions", "Tunnel", "Boundaries", "Outlet  (outlet)", "Stopping criteria"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
        for x in ["Inlet  (inlet)", "Materials", "Air", "Meshes", "Scenes"] {
            assert!(!has(&t, x), "{x} in {t:?}");
        }
        // with words, only the nodes that have both
        f.text = "drag".into();
        let t = painted(&s, &mut f, &issues);
        assert!(has(&t, "Drag coefficient") && !has(&t, "Outlet  (outlet)") && !has(&t, "Stopping criteria"), "{t:?}");
    }

    /// Set by you keeps the nodes with a value you set; Unsaved changes the nodes changed since
    /// the last save, and the folder of a deleted object. Saving empties it.
    #[test]
    fn set_by_you_and_unsaved_changes() {
        let mut s = Session::default();
        assert!(set_by_you(&s).nodes.is_empty(), "a new case has nothing set by you");
        assert!(unsaved(&s).nodes.is_empty() && unsaved(&s).loose.is_empty(), "nor anything unsaved");
        execute(&mut s, "value.set", json!({"node": "regions/Tunnel/Inlet/turbulence", "field": "length_scale", "value": "0.01 m"})).unwrap();
        execute(&mut s, "object.delete", json!({"kind": "report", "name": "Drag coefficient"})).unwrap();
        let inlet = NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Inlet".into()));
        assert!(set_by_you(&s).nodes.contains(&inlet), "{:?}", set_by_you(&s).nodes);
        let u = unsaved(&s);
        assert!(u.nodes.contains(&inlet), "{:?}", u.nodes);
        assert!(u.loose.iter().any(|p| p == "reports/Drag coefficient"), "{:?}", u.loose);
        let issues = s.case.issues();
        let mut f = TreeFilter { changed: true, ..Default::default() };
        let t = painted(&s, &mut f, &issues);
        for x in ["Regions", "Tunnel", "Inlet  (inlet)", "Reports"] {
            assert!(has(&t, x), "{x} not in {t:?}");
        }
        assert!(!has(&t, "Outlet  (outlet)") && !s.case.reports.iter().any(|r| has(&t, &r.name)), "{t:?}");
        s.mark_saved();
        assert!(unsaved(&s).nodes.is_empty(), "saved");
        let mut f = TreeFilter { mine: true, ..Default::default() };
        let t = painted(&s, &mut f, &issues);
        assert!(has(&t, "Inlet  (inlet)") && !has(&t, "Outlet  (outlet)"), "{t:?}");
    }

    /// A domain side, a reference value and a stopping criterion's limit you set are found by
    /// Set by you, on the region, the report and the criterion; FluidCraft's suggestion is not.
    #[test]
    fn set_by_you_finds_the_domain_reference_values_and_stopping_criteria() {
        let mut s = Session::default();
        execute(&mut s, "stopping.add", json!({"criterion": {"name": "Residuals", "type": "residual", "below": 1e-5}})).unwrap();
        assert!(set_by_you(&s).nodes.is_empty(), "the suggested residual limit is not yours: {:?}", set_by_you(&s).nodes);
        for (node, field, value) in [("regions/Tunnel", "domain.x_max", json!(8)), ("reports/Drag coefficient", "reference_speed", json!("20 m/s")), ("stopping/Residuals", "below", json!(1e-6))] {
            execute(&mut s, "value.set", json!({"node": node, "field": field, "value": value})).unwrap();
        }
        let mine = set_by_you(&s).nodes;
        for n in [NodeId::Setup(SetupNode::Region("Tunnel".into())), NodeId::obj(Kind::Report, "Drag coefficient"), NodeId::obj(Kind::Stop, "Residuals")] {
            assert!(mine.contains(&n), "{n:?} not in {mine:?}");
        }
    }

    /// What solution control adds is found where the tree shows it: the finite-volume numerics
    /// on the solver ("relaxation"), a residual plot by its normalisation, and a physics' Start
    /// from, set by you, on its Initial conditions.
    #[test]
    fn numerics_normalisation_and_the_flow_start_are_found() {
        let found = |s: &Session, q: &str| -> Vec<NodeId> {
            let words: Vec<String> = q.split_whitespace().map(str::to_lowercase).collect();
            tree_nodes(&s.case, true).into_iter().filter(|f| f.holds(&words)).map(|f| f.node).collect()
        };
        let mut s = Session::default();
        assert!(!found(&s, "under-relaxation").contains(&NodeId::Solver), "the lattice Boltzmann solver has no numerics to set");
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
        assert!(found(&s, "under-relaxation").contains(&NodeId::Solver) && found(&s, "numerics").contains(&NodeId::Solver));
        let plot = fluidcraft::case::Monitor { name: "My residuals".into(), ..fluidcraft::case::Monitor::residual_plot() };
        execute(&mut s, "monitor.add", json!({ "monitor": plot })).unwrap();
        execute(&mut s, "monitor.normalisation", json!({"name": "My residuals", "normalisation": "first_5"})).unwrap();
        assert!(found(&s, "first 5 iterations").contains(&NodeId::obj(Kind::Monitor, "My residuals")));
        let c = s.case.setup.physics.get(0).unwrap().name.clone();
        execute(&mut s, "value.set", json!({"node": format!("physics/{c}"), "field": "start", "value": "Uniform velocity"})).unwrap();
        let initial = NodeId::Setup(SetupNode::Model(c, crate::setuptree::Model::Initial));
        assert!(set_by_you(&s).nodes.contains(&initial), "{:?}", set_by_you(&s).nodes);
        assert!(unsaved(&s).nodes.contains(&initial), "{:?}", unsaved(&s).nodes);
    }

    /// F1 over the filter line or one of its chips opens the Glossary at Filter.
    #[test]
    fn f1_explains_the_filter() {
        let ctx = egui::Context::default();
        let s = Session::default();
        let mut f = TreeFilter::default();
        let at = |p: egui::Pos2, f: &mut TreeFilter| {
            let mut term = None;
            // hovering takes a frame to find what is under the mouse
            for _ in 0..3 {
                let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(300.0, 400.0))), events: vec![egui::Event::PointerMoved(p)], ..Default::default() };
                let out = ctx.run_ui(input, |ui| {
                    let bar = f.bar(ui);
                    assert!(bar.contains(p), "{bar:?} does not hold {p:?}");
                    term = crate::help::term_here(ui.ctx(), &s.case).map(|t| t.term);
                });
                out.drop_without_applying_deltas();
            }
            term
        };
        assert_eq!(at(egui::pos2(40.0, 12.0), &mut f), Some("Filter"), "the line");
        assert_eq!(at(egui::pos2(20.0, 36.0), &mut f), Some("Filter"), "the Problems chip");
    }

    /// Ctrl+F gives the filter line the keyboard; Enter hands it to the tree, which picks the
    /// first node shown; Esc clears the words. A click in the tree gives it the keys, a click
    /// elsewhere takes them away.
    #[test]
    fn the_filter_line_and_the_keyboard() {
        let ctx = egui::Context::default();
        let mut f = TreeFilter::default();
        let key = |k| egui::Event::Key { key: k, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() };
        let frame = |f: &mut TreeFilter, events: Vec<egui::Event>| {
            let time = ctx.input(|i| i.time) + 0.1;
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(300.0, 400.0))), time: Some(time), events, ..Default::default() };
            let out = ctx.run_ui(input, |ui| {
                f.bar(ui);
            });
            out.drop_without_applying_deltas();
        };
        frame(&mut f, vec![]);
        f.find();
        frame(&mut f, vec![]);
        frame(&mut f, vec![egui::Event::Text("inlet".into())]);
        assert_eq!(f.text, "inlet");
        assert!(f.active() && !f.keys);
        frame(&mut f, vec![key(egui::Key::Enter)]);
        assert!(f.keys, "Enter hands the keyboard to the tree");
        // the tree picks the first node it shows, unless the selected one shows
        f.pass.rows = vec![Row { node: NodeId::Solver, text: "Flow solver".into(), fold: None }];
        assert_eq!(f.take_first(&NodeId::Part), Some(NodeId::Solver));
        assert_eq!(f.take_first(&NodeId::Part), None, "once");
        // Ctrl+F again selects the words, so typing replaces them; Esc clears them
        f.find();
        frame(&mut f, vec![]);
        frame(&mut f, vec![egui::Event::Text("outlet".into())]);
        assert_eq!(f.text, "outlet");
        frame(&mut f, vec![key(egui::Key::Escape)]);
        assert_eq!(f.text, "");
        // clicks: in the tree's area the keys go to it, elsewhere they do not
        let area = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(300.0, 400.0));
        let click = |f: &mut TreeFilter, at: egui::Pos2| {
            let press = egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed: true, modifiers: Default::default() };
            let out = ctx.run_ui(egui::RawInput { events: vec![egui::Event::PointerMoved(at), press], ..Default::default() }, |_| {});
            out.drop_without_applying_deltas();
            f.track(&ctx, area, area);
        };
        click(&mut f, egui::pos2(500.0, 10.0));
        assert!(!f.has_keys(&ctx, false));
        click(&mut f, egui::pos2(100.0, 10.0));
        assert!(f.has_keys(&ctx, false) && f.has_keys(&ctx, true));
    }

    /// The case file's paths of changes are the tree's.
    #[test]
    fn changes_land_on_their_nodes() {
        for (change, path) in [
            ("setup/regions/Tunnel/boundaries/Inlet/velocity", Some("regions/Tunnel/Inlet/velocity")),
            ("setup/regions/Tunnel/zones/Fan/model", Some("regions/Tunnel/zones/Fan/model")),
            ("setup/regions/Tunnel", Some("regions/Tunnel")),
            ("setup/parts/Hull/surfaces", Some("geometry/Hull")),
            ("setup/physics/Fluid/turbulence", Some("physics/Fluid/turbulence")),
            ("setup/physics/Fluid/start/value", Some("physics/Fluid/initial")),
            ("setup/physics/Fluid/start", Some("physics/Fluid/initial")),
            ("monitors/Residuals/normalisation", Some("plots/Residuals")),
            ("solver/numerics/momentum_relaxation", Some("solvers/solver")),
            ("monitors/Drag monitor/reports", Some("plots/Drag monitor")),
            ("solver/method", Some("solvers/solver")),
            ("meshes/Mesh/controls/surfaces/Nose/size", Some("meshes/Mesh/controls/Nose")),
            ("meshes/Mesh/zones/Nose/shape/radius", Some("meshes/Mesh/zones/Nose")),
            ("meshes/Mesh/base_size", Some("meshes/Mesh")),
            ("tunnel/parts/Wing/source", Some("geometry/parts/Wing")),
            ("tunnel/stl", Some("geometry")),
            ("field_functions/Speed/expression", Some("field_functions/Speed")),
            ("stopping", Some("stopping")),
            ("reports/Fx/group", Some("reports/Fx")),
            ("scenes/Flow/group", Some("scenes/Flow")),
            ("setup/regions/Tunnel/boundaries/Inlet/group", Some("regions/Tunnel/Inlet/group")),
            ("tunnel/speed", None),
            ("study/inputs", None),
        ] {
            assert_eq!(tree_path(change).as_deref(), path, "{change}");
        }
    }

    /// The arrow keys move through the nodes on screen, open and close them and go into and out
    /// of them; a letter goes to the next node starting with it.
    #[test]
    fn the_keys_move_through_the_tree() {
        let s = Session::default();
        let issues = s.case.issues();
        let ctx = egui::Context::default();
        let mut f = TreeFilter::default();
        let region = NodeId::Setup(SetupNode::Region("Tunnel".into()));
        let inlet = NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Inlet".into()));
        draw(&ctx, &s, &mut f, &issues, &region);
        let t = draw(&ctx, &s, &mut f, &issues, &region);
        assert!(has(&t, "Inlet  (inlet)"), "{t:?}");
        let rows = f.pass.rows.clone();
        let at = |n: &NodeId| rows.iter().position(|r| &r.node == n).unwrap_or_else(|| panic!("{n:?} not drawn"));
        assert_eq!(step(&rows, &rows[3].node, Key::Down), Nav::Select(rows[4].node.clone()));
        assert_eq!(step(&rows, &rows[3].node, Key::Up), Nav::Select(rows[2].node.clone()));
        assert_eq!(step(&rows, &rows[3].node, Key::Home), Nav::Select(rows[0].node.clone()));
        assert_eq!(step(&rows, &rows[0].node, Key::Up), Nav::Nothing);
        assert_eq!(step(&rows, &NodeId::obj(Kind::Report, "gone"), Key::Down), Nav::Select(rows[0].node.clone()), "from a node not on screen");
        // Right on an open region goes into it; Left on a boundary goes out to the region
        assert_eq!(rows[at(&region)].fold, Some((region.path(), true)));
        assert!(matches!(step(&rows, &region, Key::Right), Nav::Select(n) if is_in(&n, &region)));
        assert_eq!(step(&rows, &inlet, Key::Left), Nav::Select(region.clone()));
        // Left closes the region: drawn again, its boundaries are gone
        let Nav::Fold(fold) = step(&rows, &region, Key::Left) else { panic!("Left on an open region closes it") };
        assert_eq!(fold, Fold { path: region.path(), open: false, deep: false });
        f.fold(&ctx, &fold);
        draw(&ctx, &s, &mut f, &issues, &region);
        let t = draw(&ctx, &s, &mut f, &issues, &region);
        assert!(!has(&t, "Inlet  (inlet)") && has(&t, "Tunnel"), "{t:?}");
        assert_eq!(step(&f.pass.rows, &region, Key::Right), Nav::Fold(Fold { path: region.path(), open: true, deep: false }));
        // Ctrl+Left closes the boundaries' folder too; Ctrl+Right opens everything below again
        f.fold(&ctx, &Fold { path: region.path(), open: false, deep: true });
        draw(&ctx, &s, &mut f, &issues, &region);
        f.fold(&ctx, &Fold { path: region.path(), open: true, deep: false });
        draw(&ctx, &s, &mut f, &issues, &region);
        let t = draw(&ctx, &s, &mut f, &issues, &region);
        assert!(has(&t, "Boundaries") && !has(&t, "Inlet  (inlet)"), "the region opens, its boundaries' folder stays closed: {t:?}");
        assert_eq!(step(&f.pass.rows, &region, Key::AllRight), Nav::Fold(Fold { path: region.path(), open: true, deep: true }));
        f.fold(&ctx, &Fold { path: region.path(), open: true, deep: true });
        draw(&ctx, &s, &mut f, &issues, &region);
        let t = draw(&ctx, &s, &mut f, &issues, &region);
        assert!(has(&t, "Inlet  (inlet)"), "{t:?}");
        // letters: the next node starting with one; letters typed quickly spell a name
        let rows = f.pass.rows.clone();
        let starts = |n: &NodeId, c: char| rows.iter().find(|r| &r.node == n).is_some_and(|r| r.text.to_lowercase().starts_with(c));
        let o = starting_with(&rows, &region, "o", true).expect("a node starting with o");
        assert!(starts(&o, 'o'), "{o:?}");
        assert_eq!(f.type_ahead('i', 10.0, &region), Some(inlet.clone()));
        assert_eq!(f.type_ahead('n', 10.2, &region), Some(inlet.clone()), "\"in\" spells the inlet's name");
        let t1 = f.type_ahead('t', 20.0, &inlet).expect("a node starting with t");
        let t2 = f.type_ahead('t', 20.3, &t1).expect("another node starting with t");
        assert!(starts(&t1, 't') && starts(&t2, 't') && t1 != t2, "{t1:?} {t2:?}");
    }
}
