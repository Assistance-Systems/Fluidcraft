// SPDX-License-Identifier: AGPL-3.0-or-later
//! The command palette (Ctrl+K): type a few letters to find any action, any node of the
//! simulation tree or any word of the glossary, and press Enter. STAR-CCM+ and Fluent words
//! find the FluidCraft thing too ("base size" finds the grid, "inflation" the prism layers).
//! What the selected node's menu offers is found too ("rename", "delete"), greyed entries with
//! the reason. And the glossary window, which explains every word FluidCraft uses.

use crate::nodeactions::{NodeAction, Role};
use crate::tree::NodeId;
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft::preflight::Level;
use fluidcraft_api::glossary::{self, Term};

/// Something the palette can do.
#[derive(Clone, Debug, PartialEq)]
pub enum Act {
    Initialize,
    Run,
    Step,
    Stop,
    StartOver,
    ClearSolution,
    ImportPart,
    Save,
    SaveAs,
    SaveCopy,
    Undo,
    Redo,
    Level(Level),
    Report,
    Study,
    WindComfort,
    Blender,
    DarkTheme,
    GenerateMesh,
    ClearMesh,
    ImportMesh,
    NewAirfoil,
    Glossary,
    Guide,
    /// Tutorial `k`, a lesson from the start (a place in [`crate::help::TUTORIALS`]).
    Tutorial(usize),
    About,
    ReportProblem,
    CheckUpdates,
    Jobs,
    Units,
    /// Settings: every preference of Studio.
    Settings,
    Advisor,
    Versions,
    History,
    Keys,
    Compare,
    ReportValues,
    Runs,
    SplitView,
    ResetLayout,
    SelectionBack,
    SelectionForward,
    SavedStates,
    /// File > Export flow field…
    ExportFields,
    NewCase,
    OpenCase,
    ImportSettings,
    StartPage,
    NewFieldScene(crate::scene_editor::Starter),
    NewDerivedPart(crate::derived_parts::NewPart),
    NewParameter,
    Select(NodeId),
    /// Open a recent case.
    OpenRecent(std::path::PathBuf),
    /// A field behind a panel's "More settings": open the disclosure of panel `.0`.
    More(&'static str),
    Explain(&'static str),
    /// Entry `.0` of the selected node's menu, or choice `.1` of it.
    Node(usize, Option<usize>),
}

struct Entry {
    label: String,
    /// Where it lives or what it does, shown dimmed.
    detail: String,
    /// Extra words it is found by (lower case).
    keys: String,
    act: Act,
}

fn actions() -> Vec<Entry> {
    let e = |label: &str, detail: &str, keys: &str, act: Act| Entry { label: label.into(), detail: detail.into(), keys: keys.into(), act };
    // the keys, as the keymap has them
    let key = |d: crate::keys::Do| crate::keys::plain(d);
    use crate::keys::Do;
    let mut v = vec![
        e("New case…", &format!("start a case from a template, or an empty one ({})", key(Do::NewCase)), "new template create simulation lifeboat wind tunnel", Act::NewCase),
        e("Open case…", &format!("open a case file ({})", key(Do::OpenCase)), "open load file recent", Act::OpenCase),
        e("Import settings from a case…", "bring settings from another case file, matched by name", "import settings copy physics boundaries reports", Act::ImportSettings),
        e("Start page", "templates, recent cases and recovered work", "home welcome recent start", Act::StartPage),
        e("Initialize", "set the solution up from the initial conditions without running it", "initialise initialize solution potential flow", Act::Initialize),
        e("Run", &format!("run, or go on with the solution, until the stopping criteria are met ({})", key(Do::Run)), "start solve calculate go continue iterate", Act::Run),
        e("Step", &format!("run the Step count of iterations or time steps, whatever the criteria say ({})", key(Do::Step)), "iterate once few single", Act::Step),
        e("Stop", "stop the run; results stay", "abort halt", Act::Stop),
        e("Start over", "clear the solution and run from the initial conditions", "from scratch again reinitialise", Act::StartOver),
        e("Clear solution…", "forget the solution of the latest run; its folder stays", "clear reset discard fields history", Act::ClearSolution),
        e("Import part…", "read STL, 3MF or STEP files", "stl 3mf step stp geometry load open cad", Act::ImportPart),
        e("Save case", &format!("write the case file ({})", key(Do::Save)), "save write", Act::Save),
        e("Save case as…", &format!("write the case to another file and go on with that one ({})", key(Do::SaveAs)), "save as rename move file", Act::SaveAs),
        e("Save a copy…", "write a copy to another file and go on with this one", "save copy duplicate snapshot backup export case", Act::SaveCopy),
        e("Undo", &key(Do::Undo), "back revert", Act::Undo),
        e("Redo", &key(Do::Redo), "again", Act::Redo),
        e("Keyboard shortcuts", "Help > Keyboard shortcuts: every key, where it works and what it does", "keys keyboard shortcuts hotkeys keymap key bindings", Act::Keys),
        e("History…", "Edit > History: go back to any step; the journal of commands, saved as a macro", "undo history journal log steps macro script record play replay", Act::History),
        e("Generate mesh", "make the selected or the solver's mesh, keep it with the case and show it", "mesher volume mesh grid lattice execute", Act::GenerateMesh),
        e("Clear generated mesh", "forget the kept mesh: the next run meshes first", "delete remove mesh reset", Act::ClearMesh),
        e("Import mesh file…", "a Gmsh or OpenFOAM mesh as a new mesh", "msh gmsh openfoam polymesh read mesh", Act::ImportMesh),
        e("NACA airfoil, 2D…", "a 2D mesh around a NACA four-digit section, with the flow at its Reynolds number and angle", "naca airfoil wing section 2d profile mesh lift drag", Act::NewAirfoil),
        e("Create HTML report…", "results, settings and their sources on one page", "export pdf print document", Act::Report),
        e(
            "Show report values",
            "every report's latest value, mean, minimum and maximum in a table; copy or export it",
            "report values table latest mean minimum maximum statistics numbers results forces coefficients copy excel spreadsheet csv",
            Act::ReportValues,
        ),
        e(
            "Show the runs",
            "what each run of the case answered, and what was changed from one to the next",
            "runs history results compare comparison before after change difference variant design iteration previous earlier table answer",
            Act::Runs,
        ),
        e(
            "Parameter study…",
            "several speeds, angles, sizes or files, a run for each",
            "vary design manager sweep doe table try values compare variants optimise angle of attack polar",
            Act::Study,
        ),
        e(
            "Wind comfort…",
            "how often it blows too hard for people on foot round the buildings",
            "pedestrian wind comfort nen 8100 lawson city buildings wind rose climate weather directions safety gust street",
            Act::WindComfort,
        ),
        e(
            "New parameter",
            "Tools > Parameters: a named value with a unit that numbers follow (ƒx)",
            "parameter global parameter named expression input parameter variable constant fx expression",
            Act::NewParameter,
        ),
        e("Render in Blender…", "photo-realistic picture or video of a scene (Cycles)", "blender render photo realistic video animation movie cycles export ray trace", Act::Blender),
        e("Units…", "the units numbers are shown in: SI, mm and km/h, US", "preferred units unit system si us metric imperial feet inches knots show speeds in set units", Act::Units),
        e("Settings…", "theme, mouse, layout, units and keys: every preference of Studio", "settings preferences options configure configuration theme dark light mouse orbit layout", Act::Settings),
        e("Jobs…", "runs that go on in the background", "queue batch background submit", Act::Jobs),
        e("Best practice…", "check the case against CFD guidelines; validity ladder", "advisor recommender best practice valid validity guideline check y+ domain convergence verify", Act::Advisor),
        e("Versions…", "keep, compare and restore named versions of the case", "snapshot history compare diff restore", Act::Versions),
        e("Compare with a case…", "what differs between this case and another case file, with Take this value", "diff compare cases tree comparison differences merge take", Act::Compare),
        e("Saved states…", "open a moment a run saved (also while it runs), or continue from a restart file", "solution history auto save simulation file intermediate results mellomlagring open restart vtu kcs", Act::SavedStates),
        e("Export flow field…", "the flow field for ParaView, of the run or any saved state; every saved step as a time series", "export vtk vtu vtm pvd paraview visit time series animation solution data", Act::ExportFields),
        e("Split view", "two views side by side, or back to one (View > Layout)", "layout split side by side stacked four tabs windows tile arrange workspace", Act::SplitView),
        e("Reset layout", "one view in the work area", "layout split workspace arrange standard", Act::ResetLayout),
        e("Back", "the previous selection in the tree (Alt+Left)", "previous selection history undo navigation", Act::SelectionBack),
        e("Forward", "the next selection in the tree (Alt+Right)", "next selection history navigation", Act::SelectionForward),
        e("Dark theme", "switch light/dark", "theme colours colors night", Act::DarkTheme),
        e("Glossary", "every FluidCraft word explained, with STAR-CCM+ and Fluent names", "help words dictionary terms", Act::Glossary),
        e("User guide", "the manual, inside Studio (F1 explains the field under the mouse)", "help manual documentation docs guide read more f1", Act::Guide),
        e("Check for updates", "look for a newer FluidCraft release on GitHub", "update upgrade new version release download latest", Act::CheckUpdates),
        e("Report a problem…", "bug report, crash, something wrong: a report you can copy or open as a GitHub issue", "help bug feil error crash report issue feedback problem", Act::ReportProblem),
        e("About FluidCraft", "version, licence, commercial licence and trademarks", "help version licence license credits", Act::About),
    ];
    for (k, t) in crate::help::TUTORIALS.iter().enumerate() {
        v.push(e(&format!("Tutorial {k}: {}", t.title()), "a lesson that does one case from the start, step by step", "help learn lesson tutorial training course opplæring lære how to guide first run example car drag per part wheels mirrors", Act::Tutorial(k)));
    }
    // the fields behind "More settings" are found too, and open it
    for h in crate::more::hidden() {
        v.push(e(h.label, h.where_, "more settings advanced hidden field expert", Act::More(h.panel)));
    }
    for l in Level::ALL {
        v.push(e(&format!("Fidelity: {}", l.label()), l.purpose(), "level accuracy quality mesh size base size coarse fine", Act::Level(l)));
    }
    v
}

/// "Open recent: <name>" for each recent case that is still there, pinned ones first.
fn recent_entries(recent: &[crate::recent::Entry]) -> Vec<Entry> {
    recent
        .iter()
        .filter(|e| e.there)
        .map(|e| {
            let (name, dir) = crate::recent::split(&e.path);
            Entry {
                label: format!("Open recent: {name}"),
                detail: if e.pinned { format!("pinned, in {dir}") } else { format!("in {dir}") },
                keys: "open recent case file load history pinned".into(),
                act: Act::OpenRecent(e.path.clone()),
            }
        })
        .collect()
}

fn nodes(case: &Case, has_part: bool) -> Vec<Entry> {
    // every node of the tree, found by its kind too ("calm sea", "dfbi", "velocity inlet") and by
    // what the tree shows beside it ("sst")
    let mut v: Vec<Entry> = crate::treefilter::tree_nodes(case, has_part)
        .into_iter()
        .map(|f| Entry { label: f.node.label(), detail: format!("go to: {}", f.folder), keys: format!("{} {}", f.shown, f.keys), act: Act::Select(f.node) })
        .collect();
    let planned = fluidcraft_api::scenes::planned_fields(case);
    let fields: Vec<&str> = planned.iter().map(|(n, _, _)| *n).collect();
    for s in crate::scene_editor::Starter::ALL.into_iter().filter(|s| s.offered(&fields)) {
        v.push(Entry {
            label: format!("New field scene: {}", s.label()),
            detail: "Scenes > New scene > Field scene".into(),
            keys: "scene new field scalar vector streamline contour plot post-processing displayer section isosurface".into(),
            act: Act::NewFieldScene(s),
        });
    }
    for k in crate::derived_parts::NewPart::ALL {
        v.push(Entry {
            label: format!("New derived part: {}", k.label().trim_end_matches('…')),
            detail: "Derived parts > New derived part".into(),
            keys: "derived part new plane section sphere box cylinder line point probe plot stl surface shape isosurface threshold".into(),
            act: Act::NewDerivedPart(k),
        });
    }
    v
}

/// What the menu of the selected node (`node`, its label) offers: each entry, and each choice of
/// a submenu; greyed ones say why. The New … menus Studio builds are found as actions above.
fn node_entries(node: &str, list: &[NodeAction]) -> Vec<Entry> {
    let keys = |r: Role| match r {
        Role::Default => "open edit properties show",
        Role::New => "new add create",
        Role::Rename => "rename name",
        Role::Duplicate => "duplicate clone copy",
        Role::Copy => "copy clipboard",
        Role::Paste => "paste clipboard insert",
        Role::PasteValues => "paste values properties settings copy ctrl+shift+v",
        Role::Delete => "delete remove erase",
        Role::Kind => "",
        Role::Help => "help what is this glossary explain",
    };
    let detail = |a: &NodeAction, shortcut: Option<&str>| match (&a.why_not, shortcut) {
        (Some(w), _) => format!("not now: {w}"),
        (None, Some(k)) => format!("{k}, on the selected node"),
        (None, None) => "on the selected node".into(),
    };
    let mut v = vec![];
    for (i, a) in list.iter().enumerate() {
        if a.items.is_empty() && a.studio == Some("menu") {
            continue;
        }
        if a.items.is_empty() {
            let label = format!("{}: {node}", a.label.trim_end_matches('…'));
            // its key as the keymap words it, where the entry has one
            let key = a.shortcut.and(crate::keys::of_role(a.role)).map(crate::keys::plain);
            v.push(Entry { label, detail: detail(a, key.as_deref()), keys: keys(a.role).into(), act: Act::Node(i, None) });
        }
        for (j, c) in a.items.iter().enumerate() {
            let why = a.why_not.as_ref().or(c.why_not.as_ref());
            let detail = match why {
                Some(w) => format!("not now: {w}"),
                None => format!("{node}{}", if c.checked == Some(true) { " (now)" } else { "" }),
            };
            v.push(Entry { label: format!("{}: {}", a.label, c.label), detail, keys: keys(a.role).into(), act: Act::Node(i, Some(j)) });
        }
    }
    v
}

fn terms() -> Vec<Entry> {
    glossary::TERMS
        .iter()
        .map(|t: &Term| Entry {
            label: format!("What is \"{}\"?", t.term),
            detail: t.plain.split(". ").next().unwrap_or("").to_string(),
            keys: format!("{} {} {} {}", t.term, t.also.join(" "), t.star_ccm, t.fluent).to_lowercase(),
            act: Act::Explain(t.term),
        })
        .collect()
}

/// How well `e` matches the words of `q`: `None` when a word is missing; lower is better. The
/// label counts most: one that starts with the whole query ("sea mesh" finds "Sea mesh plan"
/// before "Sea water"), then one holding every word, then one with the first word.
fn score(e: &Entry, q: &str) -> Option<usize> {
    let label = e.label.to_lowercase();
    let hay = format!("{label} {} {}", e.detail.to_lowercase(), e.keys);
    let words: Vec<&str> = q.split_whitespace().collect();
    if words.iter().any(|w| !hay.contains(w)) {
        return None;
    }
    let first = words.first().copied().unwrap_or("");
    let every = words.iter().all(|w| label.contains(w));
    Some(if label.starts_with(&words.join(" ")) {
        0
    } else if every && label.starts_with(first) {
        1
    } else if every {
        2
    } else if label.starts_with(first) {
        3
    } else if label.contains(first) {
        4
    } else if e.keys.contains(first) {
        5
    } else {
        6
    })
}

/// The best matches for `query`, actions and nodes before glossary words.
#[cfg(test)]
fn matches(case: &Case, has_part: bool, query: &str) -> Vec<Entry> {
    matches_with(case, has_part, None, &[], query)
}

/// [`matches`], with what the selected node's menu offers (its label, its menu) among the actions.
fn matches_with(case: &Case, has_part: bool, node: Option<(&str, &[NodeAction])>, recent: &[crate::recent::Entry], query: &str) -> Vec<Entry> {
    let q = query.trim().to_lowercase();
    let mut all: Vec<(usize, usize, Entry)> = vec![];
    let mut acts = actions();
    acts.extend(recent_entries(recent));
    if let Some((label, menu)) = node {
        acts.extend(node_entries(label, menu));
    }
    for (group, list) in [acts, nodes(case, has_part), terms()].into_iter().enumerate() {
        for e in list {
            if q.is_empty() && group == 2 {
                continue;
            }
            if let Some(s) = score(&e, &q) {
                all.push((s, group, e));
            }
        }
    }
    all.sort_by_key(|(s, g, _)| (*s, *g));
    all.into_iter().map(|(_, _, e)| e).take(14).collect()
}

#[derive(Default)]
pub struct Palette {
    pub open: bool,
    query: String,
    sel: usize,
    focus: bool,
}

impl Palette {
    pub fn toggle(&mut self) {
        self.open = !self.open;
        self.query.clear();
        self.sel = 0;
        self.focus = self.open;
    }

    /// Draw the palette; returns what was picked. `node` is the selected node's label and menu.
    pub fn show(&mut self, ctx: &egui::Context, case: &Case, has_part: bool, node: Option<(&str, &[NodeAction])>, recent: &[crate::recent::Entry]) -> Option<Act> {
        if !self.open {
            return None;
        }
        let list = matches_with(case, has_part, node, recent, &self.query);
        let (up, down, enter, esc) =
            ctx.input(|i| (i.key_pressed(egui::Key::ArrowUp), i.key_pressed(egui::Key::ArrowDown), i.key_pressed(egui::Key::Enter), i.key_pressed(egui::Key::Escape)));
        if down {
            self.sel = (self.sel + 1).min(list.len().saturating_sub(1));
        }
        if up {
            self.sel = self.sel.saturating_sub(1);
        }
        self.sel = self.sel.min(list.len().saturating_sub(1));
        let mut picked = None;
        egui::Window::new("Search").title_bar(false).resizable(false).anchor(egui::Align2::CENTER_TOP, [0.0, 70.0]).fixed_size([520.0, 0.0]).show(ctx, |ui| {
            let r =
                ui.add(egui::TextEdit::singleline(&mut self.query).hint_text("Type an action, a tree node or a word (e.g. run, inlet, base size)…").desired_width(f32::INFINITY));
            if self.focus {
                r.request_focus();
                self.focus = false;
            }
            if r.changed() {
                self.sel = 0;
            }
            ui.separator();
            if list.is_empty() {
                ui.weak("Nothing found. Try another word, or open the Glossary.");
            }
            for (i, e) in list.iter().enumerate() {
                let text = RichText::new(&e.label).strong();
                let resp = ui
                    .horizontal(|ui| {
                        let b = ui.selectable_label(i == self.sel, text);
                        ui.label(RichText::new(&e.detail).weak().small());
                        b
                    })
                    .inner;
                if i == self.sel && (up || down) {
                    resp.scroll_to_me(None);
                }
                if resp.clicked() {
                    picked = Some(e.act.clone());
                }
            }
            ui.add_space(2.0);
            ui.weak("Up and Down to move, Enter to pick, Esc to close");
        });
        if enter {
            picked = list.get(self.sel).map(|e| e.act.clone());
        }
        if esc || picked.is_some() {
            self.open = false;
        }
        picked
    }
}

/// The glossary window: search the words and read what they mean.
#[derive(Default)]
pub struct GlossaryWindow {
    pub open: bool,
    pub query: String,
    /// Bring the window to the front at the next frame (F1 opened it at a word).
    raise: bool,
}

impl GlossaryWindow {
    pub fn show_term(&mut self, term: &str) {
        self.open = true;
        self.query = term.to_string();
        self.raise = true;
    }

    /// Returns the user guide section an entry's Read more asked for (its anchor).
    pub fn show(&mut self, ctx: &egui::Context) -> Option<&'static str> {
        let mut open = self.open;
        let mut guide = None;
        let shown = crate::modal::window(ctx, "Glossary").open(&mut open).default_size([460.0, 420.0]).show(ctx, |ui| {
            ui.add(egui::TextEdit::singleline(&mut self.query).hint_text("Search, also by STAR-CCM+ or Fluent name").desired_width(f32::INFINITY));
            ui.separator();
            egui::ScrollArea::vertical().show(ui, |ui| {
                let exact = glossary::lookup(&self.query);
                let mut hits = glossary::search(&self.query);
                if let Some(x) = exact {
                    hits.retain(|t| t.term != x.term);
                    hits.insert(0, x);
                }
                for t in hits {
                    ui.label(RichText::new(t.term).strong());
                    ui.label(t.plain);
                    let syn: Vec<String> =
                        [("STAR-CCM+", t.star_ccm), ("Fluent", t.fluent)].iter().filter(|(_, v)| !v.is_empty() && *v != "–").map(|(k, v)| format!("{k}: {v}")).collect();
                    if !syn.is_empty() {
                        ui.label(RichText::new(syn.join("   ")).weak().small());
                    }
                    if let Some(a) = t.guide() {
                        if ui.small_button("Read more").on_hover_text("The user guide's section on it").clicked() {
                            guide = Some(a);
                        }
                    }
                    ui.add_space(6.0);
                }
            });
        });
        if let Some(r) = shown.filter(|_| std::mem::take(&mut self.raise)) {
            ctx.move_to_top(r.response.layer_id);
        }
        self.open = open;
        guide
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_field_behind_more_settings_is_still_found_and_opens_the_disclosure() {
        let found = matches(&Case::default(), false, "growth rate");
        assert!(found.iter().any(|e| e.act == Act::More(crate::automesh::PANEL)), "{:?}", found.iter().map(|e| &e.label).collect::<Vec<_>>());
        assert!(matches(&Case::default(), false, "first layer").iter().any(|e| matches!(e.act, Act::More(_))));
        assert!(matches(&Case::default(), false, "more settings").iter().any(|e| matches!(e.act, Act::More(_))));
    }

    #[test]
    fn recent_cases_are_found_by_name_and_missing_ones_are_left_out() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-palette-recent-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let here = dir.join("wing.fluidcraft.toml");
        std::fs::write(&here, "").unwrap();
        let mut r = crate::recent::RecentCases::default();
        r.push(&here);
        r.push(&dir.join("gone.fluidcraft.toml"));
        let found = matches_with(&Case::default(), false, None, &r.entries(), "open recent wing");
        assert_eq!(found[0].label, "Open recent: wing.fluidcraft.toml");
        assert_eq!(found[0].act, Act::OpenRecent(std::path::absolute(&here).unwrap()));
        assert!(matches_with(&Case::default(), false, None, &r.entries(), "open recent gone").iter().all(|e| !e.label.starts_with("Open recent")));
        std::fs::remove_dir_all(&dir).ok();
    }

    use super::*;
    use fluidcraft::case::Kind;

    #[test]
    fn finds_actions_nodes_and_synonyms() {
        let c = Case::default();
        let first = |q: &str| matches(&c, true, q).into_iter().next().map(|e| e.act);
        assert_eq!(first("run"), Some(Act::Run));
        assert_eq!(first("step"), Some(Act::Step));
        assert_eq!(first("initialize"), Some(Act::Initialize));
        assert_eq!(first("clear solution"), Some(Act::ClearSolution));
        let inlet = NodeId::Setup(crate::setuptree::SetupNode::Boundary("Tunnel".into(), "Inlet".into()));
        assert_eq!(first("inlet"), Some(Act::Select(inlet)));
        // a boundary is also found by its type
        assert!(matches(&c, true, "slip wall").iter().any(|e| e.act == Act::Select(NodeId::Setup(crate::setuptree::SetupNode::Boundary("Tunnel".into(), "Tunnel sides".into())))));
        assert_eq!(first("drag coef"), Some(Act::Select(NodeId::obj(Kind::Report, "Drag coefficient"))));
        // a STAR-CCM+ word finds the FluidCraft thing
        assert!(matches(&c, true, "inflation").iter().any(|e| e.act == Act::Explain("Prism layers")));
        assert!(matches(&c, true, "base size").iter().any(|e| matches!(e.act, Act::Level(_))));
        assert!(matches(&c, true, "zzzz").is_empty());
        // an empty query lists actions and nodes, not the whole glossary
        assert!(matches(&c, true, "").iter().all(|e| !matches!(e.act, Act::Explain(_))));
        assert_eq!(first("new case"), Some(Act::NewCase));
        assert_eq!(first("start page"), Some(Act::StartPage));
        assert!(matches(&c, true, "template").iter().any(|e| e.act == Act::NewCase));
        assert_eq!(first("save a copy"), Some(Act::SaveCopy));
        assert!(matches(&c, true, "save as").iter().any(|e| e.act == Act::SaveAs));
        assert!(matches(&c, true, "manual").iter().any(|e| e.act == Act::Guide));
        // a lesson is found by what it teaches
        assert!(matches(&c, true, "tutorial").iter().any(|e| e.act == Act::Tutorial(1)));
        assert!(matches(&c, true, "drag per part").iter().any(|e| e.act == Act::Tutorial(1)));
    }

    /// What the selected node's menu offers is found too, by its words and its keys' words;
    /// what the node cannot do says why.
    #[test]
    fn finds_what_the_selected_node_can_do() {
        let c = Case::default();
        let st = crate::nodeactions::State::default();
        let report = NodeId::obj(Kind::Report, "Drag coefficient");
        let menu = crate::nodeactions::actions(&c, &report, st);
        let found = |q: &str| matches_with(&c, true, Some(("Drag coefficient", &menu)), &[], q);
        let first = found("rename").into_iter().next().unwrap();
        assert_eq!(first.label, "Rename: Drag coefficient");
        assert_eq!(first.act, Act::Node(menu.iter().position(|a| a.role == Role::Rename).unwrap(), None));
        assert!(first.detail.starts_with("F2"), "{}", first.detail);
        assert!(found("remove").iter().any(|e| e.label == "Delete: Drag coefficient"));
        assert!(found("stop when").iter().any(|e| e.label == "Stop when converged: Drag coefficient"));
        // the solver cannot be deleted: found, with the reason
        let menu = crate::nodeactions::actions(&c, &NodeId::Solver, st);
        let delete = matches_with(&c, true, Some(("Solver", &menu)), &[], "delete").into_iter().find(|e| e.label == "Delete: Solver").unwrap();
        assert_eq!(delete.detail, "not now: A case has one solver");
        // the choices of a submenu, the current one marked
        let switch = matches_with(&c, true, Some(("Solver", &menu)), &[], "switch solver lattice").into_iter().next().unwrap();
        assert!(matches!(switch.act, Act::Node(_, Some(0))), "{}", switch.label);
        assert!(switch.detail.ends_with("(now)"), "{}", switch.detail);
    }

    #[test]
    fn finds_the_nodes_of_a_setup_case() {
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(serde_json::json!({"template": "free_fall_lifeboat", "hull": "hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0})).unwrap();
        let c = Case::from_template(&t);
        let first = |q: &str| matches(&c, true, q).into_iter().next().map(|e| e.act);
        use crate::setuptree::SetupNode;
        assert_eq!(first("open sea"), Some(Act::Select(NodeId::Setup(SetupNode::Boundary("Sea".into(), "Open sea".into())))));
        assert_eq!(first("launch"), Some(Act::Select(NodeId::Setup(SetupNode::Launch("Lifeboat".into())))));
        // every word of the query in the label beats the first word only
        assert_eq!(first("sea mesh"), Some(Act::Select(NodeId::Setup(SetupNode::SeaMesh("Sea".into())))));
        assert!(matches(&c, true, "calm sea").iter().any(|e| e.act == Act::Select(NodeId::Setup(SetupNode::Boundary("Sea".into(), "Open sea".into())))));
        // the wind tunnel's part is not offered for a lifeboat
        assert!(matches(&c, true, "part").iter().all(|e| e.act != Act::Select(NodeId::Part)));
    }

    /// A wind tunnel's fluid, physics and region are found as the setup's nodes, as in any case.
    #[test]
    fn finds_the_wind_tunnels_setup_nodes() {
        use crate::setuptree::{Model, SetupNode};
        let c = Case::default();
        let found = |q: &str, n: SetupNode| matches(&c, true, q).iter().any(|e| e.act == Act::Select(NodeId::Setup(n.clone())));
        assert!(found("air", SetupNode::Material("Air".into())));
        assert!(found("fluid", SetupNode::Physics("Fluid".into())));
        assert!(found("turbulence", SetupNode::Model("Fluid".into(), Model::Turbulence)));
        assert!(found("tunnel", SetupNode::Region("Tunnel".into())));
        assert!(found("inlet", SetupNode::Boundary("Tunnel".into(), "Inlet".into())));
    }
}
