// SPDX-License-Identifier: AGPL-3.0-or-later
//! Help in Studio. F1 opens the Glossary at the word under the mouse (a field's name or a node of
//! the tree), else at the field being typed in, else at the node selected in the tree; Help >
//! What is this? does the same for the selected node. A glossary entry the user guide says more
//! about has Read more, which shows the guide's section in a window: the guide is built into
//! Studio, so it is there without a network or a browser.

use crate::tree::NodeId;
use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, Kind};
use fluidcraft_api::glossary::{self, Term};
use std::sync::OnceLock;

/// The user guide (docs/user-guide.md), as Studio was built with it.
pub const GUIDE: &str = include_str!("../../docs/user-guide.md");

/// A tutorial (docs/tutorials/), as Studio was built with it: a lesson that does one case from
/// the start, step by step.
pub struct Tutorial {
    /// Its file in docs/tutorials/: the online version, with its pictures, has the same name.
    pub file: &'static str,
    pub text: &'static str,
}

impl Tutorial {
    /// What the lesson is about, from its title ("Tutorial 1: A car in the wind tunnel" gives "A
    /// car in the wind tunnel").
    pub fn title(&self) -> &str {
        let first = self.text.lines().find(|l| l.starts_with("# ")).map_or("", |l| l[2..].trim());
        first.split_once(": ").map_or(first, |(_, t)| t)
    }

    /// Where the online version, with its pictures, is.
    pub fn url(&self) -> String {
        format!("https://github.com/Assistance-Systems/Fluidcraft/blob/main/docs/tutorials/{}", self.file)
    }
}

/// The tutorials, in the order of their numbers (the number in a tutorial's title is its place
/// in the list).
pub const TUTORIALS: [Tutorial; 4] = [
    Tutorial { file: "00-first-run.md", text: include_str!("../../docs/tutorials/00-first-run.md") },
    Tutorial { file: "01-car-drag-per-part.md", text: include_str!("../../docs/tutorials/01-car-drag-per-part.md") },
    Tutorial { file: "02-wing-section-2d.md", text: include_str!("../../docs/tutorials/02-wing-section-2d.md") },
    Tutorial { file: "03-pipe-bend.md", text: include_str!("../../docs/tutorials/03-pipe-bend.md") },
];

/// The words seen in this pass: what F1 can explain.
#[derive(Clone, Default)]
struct Seen {
    pass: u64,
    /// The term of the field name or node under the mouse.
    hovered: Option<&'static str>,
    /// The node under the mouse, whatever its name.
    node: Option<NodeId>,
    /// Field names drawn, and where: the one on the row of the field being typed in explains it.
    labels: Vec<(egui::Rect, &'static str)>,
}

fn seen_id() -> egui::Id {
    egui::Id::unique("fluidcraft_help_seen")
}

fn with_seen(ctx: &egui::Context, f: impl FnOnce(&mut Seen)) {
    let pass = ctx.cumulative_pass_nr();
    ctx.data_mut(|d| {
        let s = d.get_temp_mut_or_default::<Seen>(seen_id());
        if s.pass != pass {
            *s = Seen { pass, ..Default::default() };
        }
        f(s)
    });
}

/// `r` is a field's name (or a node) that glossary term `t` explains: show `t` on hover, and let
/// F1 open it.
pub fn explained(r: egui::Response, t: &'static Term) -> egui::Response {
    about(&r, t);
    r.on_hover_text(glossary::tooltip(t))
}

/// F1 over `r` opens glossary term `t`; `r` keeps its own hover text.
pub fn about(r: &egui::Response, t: &'static Term) {
    let (rect, hovered) = (r.rect, r.hovered());
    with_seen(&r.ctx, |s| {
        s.labels.push((rect, t.term));
        if hovered {
            s.hovered = Some(t.term);
        }
    });
}

/// `r` draws tree node `n`: F1 over it explains what kind of thing it is.
pub fn node(r: &egui::Response, n: &NodeId) {
    if r.hovered() {
        with_seen(&r.ctx, |s| s.node = Some(n.clone()));
    }
}

/// The glossary entry F1 explains in this pass: the field name or node under the mouse, else the
/// field being typed in (by the name on its row); None when there is neither.
pub fn term_here(ctx: &egui::Context, case: &Case) -> Option<&'static Term> {
    let pass = ctx.cumulative_pass_nr();
    let s = ctx.data(|d| d.get_temp::<Seen>(seen_id())).filter(|s| s.pass == pass)?;
    if let Some(t) = s.hovered.and_then(glossary::lookup) {
        return Some(t);
    }
    if let Some(t) = s.node.as_ref().and_then(|n| node_term(n, case)) {
        return Some(t);
    }
    let at = ctx.memory(|m| m.focused()).and_then(|id| ctx.read_response(id))?.rect;
    row_label(&s.labels, at).and_then(glossary::lookup)
}

/// The glossary entry of the field name under the mouse or of the field being typed in, as the
/// last pass saw it (for the description strip, which is drawn before the fields): not the node
/// under the mouse, whose kind the strip does not describe.
pub fn field_term(ctx: &egui::Context) -> Option<&'static Term> {
    let s = ctx.data(|d| d.get_temp::<Seen>(seen_id()))?;
    if let Some(t) = s.hovered.and_then(glossary::lookup) {
        return Some(t);
    }
    let at = ctx.memory(|m| m.focused()).and_then(|id| ctx.read_response(id))?.rect;
    row_label(&s.labels, at).and_then(glossary::lookup)
}

/// The field name on the row of `at`: the nearest name before it on the same line.
fn row_label(labels: &[(egui::Rect, &'static str)], at: egui::Rect) -> Option<&'static str> {
    let y = at.center().y;
    labels
        .iter()
        .filter(|(r, _)| (r.center().y - y).abs() <= r.height().max(at.height()) / 2.0 && r.center().x < at.min.x)
        .max_by(|a, b| a.0.max.x.total_cmp(&b.0.max.x))
        .map(|(_, t)| *t)
}

/// The glossary entry for what kind of thing a tree node is.
pub fn node_term(n: &NodeId, case: &Case) -> Option<&'static Term> {
    let word = match n {
        NodeId::Setup(s) => s.word(&case.setup).to_string(),
        NodeId::Obj(k, _) => kind_term(*k).to_string(),
        NodeId::TunnelPart(_) => "Part".into(),
        NodeId::PartSurface(..) => "Geometry surface".into(),
        NodeId::MeshControl(..) => "Surface control".into(),
        NodeId::MeshZone(..) => "Refinement zone".into(),
        NodeId::SolverPart(p) => p.word().into(),
        NodeId::Group(..) => "Group".into(),
        NodeId::Displayer(..) => "Displayer".into(),
        NodeId::RenderTest => return None,
        n => n.label(),
    };
    glossary::lookup(&word)
}

fn kind_term(k: Kind) -> &'static str {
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

// ------------------------------------------------------------------------ the user guide

/// A heading of the guide.
#[derive(Clone, Debug, PartialEq)]
pub struct Heading {
    pub level: usize,
    pub title: String,
    /// Its anchor, as GitHub and the packaged HTML guide make it ("undo-and-redo").
    pub anchor: String,
    /// Its line in the guide.
    line: usize,
}

/// The anchor of a heading: lower case, spaces as dashes, only letters, digits, dashes and
/// underscores (as GitHub and `cargo xtask docs` make them).
pub fn anchor(title: &str) -> String {
    title.trim().to_lowercase().chars().filter_map(|c| if c == ' ' { Some('-') } else if c.is_alphanumeric() || c == '-' || c == '_' { Some(c) } else { None }).collect()
}

/// The guide's headings, outside code blocks.
pub fn headings(text: &str) -> Vec<Heading> {
    let mut code = false;
    let mut v = vec![];
    for (line, l) in text.lines().enumerate() {
        if l.trim_start().starts_with("```") {
            code = !code;
        } else if !code && l.starts_with('#') {
            let level = l.chars().take_while(|c| *c == '#').count();
            let title = l[level..].trim().to_string();
            v.push(Heading { level, anchor: anchor(&title), title, line });
        }
    }
    v
}

/// The headings of the user guide (`None`) or of tutorial `k`.
fn doc_headings(tutorial: Option<usize>) -> &'static [Heading] {
    static H: OnceLock<Vec<Vec<Heading>>> = OnceLock::new();
    let all = H.get_or_init(|| std::iter::once(GUIDE).chain(TUTORIALS.iter().map(|t| t.text)).map(headings).collect());
    &all[tutorial.map_or(0, |k| k.min(TUTORIALS.len() - 1) + 1)]
}

/// The lines of the guide's section `anchor`, up to the next heading of its level or above; the
/// whole guide for "" (or an anchor it does not have).
pub fn section<'a>(text: &'a str, heads: &[Heading], anchor: &str) -> Vec<&'a str> {
    let lines: Vec<&str> = text.lines().collect();
    let Some(i) = heads.iter().position(|h| h.anchor == anchor) else { return lines };
    let end = heads[i + 1..].iter().find(|h| h.level <= heads[i].level).map_or(lines.len(), |h| h.line);
    lines[heads[i].line..end].to_vec()
}

/// Markdown's marks taken out of a line of text: links keep their words, and `**`, `*` (around
/// words) and backticks go.
pub fn plain(s: &str) -> String {
    let mut out = String::new();
    let mut rest = s;
    while let Some(i) = rest.find('[') {
        let link = rest[i..].find("](").and_then(|j| rest[i + j..].find(')').map(|k| (j, j + k)));
        match link {
            Some((j, k)) => {
                out.push_str(&rest[..i]);
                out.push_str(&rest[i + 1..i + j]);
                rest = &rest[i + k + 1..];
            }
            None => {
                out.push_str(&rest[..=i]);
                rest = &rest[i + 1..];
            }
        }
    }
    out.push_str(rest);
    let out = out.replace("**", "").replace('`', "");
    // a lone * between words (2 * U_inf) stays; one that opens or closes an *emphasis* goes
    let c: Vec<char> = out.chars().collect();
    let gap = |x: Option<&char>| x.is_none_or(|c| c.is_whitespace() || c.is_ascii_punctuation());
    c.iter()
        .enumerate()
        .filter(|(i, ch)| {
            let (before, after) = (i.checked_sub(1).and_then(|j| c.get(j)), c.get(i + 1));
            **ch != '*' || !((gap(before) && !gap(after)) || (!gap(before) && gap(after)))
        })
        .map(|(_, ch)| *ch)
        .collect()
}

/// A run of text in a line of markdown, with the marks that apply to it.
#[derive(Clone, Debug, Default, PartialEq)]
struct Span {
    text: String,
    bold: bool,
    italic: bool,
    code: bool,
}

/// A line of markdown as runs of text: `**bold**` (a name in the program), `*italic*` and `code`
/// marked, links as their words. The words are [`plain`]'s.
fn spans(s: &str) -> Vec<Span> {
    // the links first, as plain does: [words](where) is words
    let mut text = String::new();
    let mut rest = s;
    while let Some(i) = rest.find('[') {
        match rest[i..].find("](").and_then(|j| rest[i + j..].find(')').map(|k| (j, j + k))) {
            Some((j, k)) => {
                text.push_str(&rest[..i]);
                text.push_str(&rest[i + 1..i + j]);
                rest = &rest[i + k + 1..];
            }
            None => {
                text.push_str(&rest[..=i]);
                rest = &rest[i + 1..];
            }
        }
    }
    text.push_str(rest);
    let c: Vec<char> = text.chars().collect();
    // a * between words (2 * U_inf) is a star; one that opens or closes an *emphasis* is a mark
    let gap = |x: Option<&char>| x.is_none_or(|c| c.is_whitespace() || c.is_ascii_punctuation());
    let (mut out, mut now) = (vec![], Span::default());
    let mut i = 0;
    let flush = |out: &mut Vec<Span>, now: &mut Span| {
        if !now.text.is_empty() {
            let marks = Span { text: String::new(), ..*now };
            out.push(std::mem::replace(now, marks));
        }
    };
    while i < c.len() {
        let (before, after) = (i.checked_sub(1).and_then(|j| c.get(j)), c.get(i + 1));
        if c[i] == '`' {
            flush(&mut out, &mut now);
            now.code = !now.code;
        } else if c[i] == '*' && !now.code && after == Some(&'*') {
            flush(&mut out, &mut now);
            now.bold = !now.bold;
            i += 1;
        } else if c[i] == '*' && !now.code && ((gap(before) && !gap(after)) || (!gap(before) && gap(after))) {
            flush(&mut out, &mut now);
            now.italic = !now.italic;
        } else {
            now.text.push(c[i]);
        }
        i += 1;
    }
    flush(&mut out, &mut now);
    out
}

/// A line of markdown as the text of a label: the names of the program (`**bold**`) bright,
/// `code` in the code font, `*italic*` slanted.
fn rich(ui: &egui::Ui, s: &str) -> egui::text::LayoutJob {
    let body = egui::TextStyle::Body.resolve(ui.style());
    let v = ui.visuals();
    let mut job = egui::text::LayoutJob::default();
    for sp in spans(s) {
        let format = egui::TextFormat {
            font_id: if sp.code { egui::FontId::monospace(body.size) } else { body.clone() },
            color: if sp.bold { v.strong_text_color() } else { v.text_color() },
            italics: sp.italic,
            background: if sp.code { v.code_bg_color } else { egui::Color32::TRANSPARENT },
            ..Default::default()
        };
        job.append(&sp.text, 0.0, format);
    }
    job
}

/// A list item's line, as it is drawn: its text behind the marker ("•" for `- ` and `* `, the
/// number for `1. `). The lines that follow it, indented, belong to it. None for another line.
fn list_item(t: &str) -> Option<String> {
    if let Some(item) = t.strip_prefix("- ").or_else(|| t.strip_prefix("* ")) {
        return Some(format!("•  {}", item.trim_start()));
    }
    let digits = t.chars().take_while(char::is_ascii_digit).count();
    let rest = t[digits..].strip_prefix(". ").filter(|r| digits > 0 && !r.trim().is_empty())?;
    Some(format!("{}.  {}", &t[..digits], rest.trim_start()))
}

/// Draw markdown lines: headings, paragraphs, lists, tables (a row per entry) and code; pictures
/// are left out (the HTML guide has them).
fn render(ui: &mut egui::Ui, lines: &[&str]) {
    let mut para = String::new();
    let mut code: Option<String> = None;
    let flush = |ui: &mut egui::Ui, para: &mut String| {
        if !para.is_empty() {
            ui.label(rich(ui, para));
            para.clear();
        }
    };
    let mut header = true;
    let mut rows = 0;
    for l in lines {
        let t = l.trim();
        if t.starts_with("```") {
            flush(ui, &mut para);
            match code.take() {
                Some(c) => {
                    egui::Frame::group(ui.style()).show(ui, |ui| ui.label(RichText::new(c.trim_end()).monospace()));
                }
                None => code = Some(String::new()),
            }
            continue;
        }
        if let Some(c) = code.as_mut() {
            c.push_str(l);
            c.push('\n');
            continue;
        }
        if !t.starts_with('|') {
            header = true;
        }
        if t.is_empty() {
            flush(ui, &mut para);
            ui.add_space(4.0);
        } else if t.starts_with('#') {
            flush(ui, &mut para);
            let level = t.chars().take_while(|c| *c == '#').count();
            let title = plain(t[level..].trim());
            ui.add_space(4.0);
            ui.label(match level {
                1 | 2 => RichText::new(title).heading(),
                3 => RichText::new(title).strong().size(16.0),
                _ => RichText::new(title).strong(),
            });
        } else if t.starts_with("![") || (t.starts_with("<a href=") && t.contains("site/assets/fluidcraft.svg")) {
            // Pictures are online. Studio draws the guide icon in the toolbar.
        } else if t.starts_with('|') {
            flush(ui, &mut para);
            let cells: Vec<String> = t.trim_matches('|').split('|').map(|c| plain(c.trim())).collect();
            if cells.iter().all(|c| c.chars().all(|ch| matches!(ch, '-' | ':' | ' '))) {
                continue;
            }
            if std::mem::take(&mut header) {
                ui.label(RichText::new(cells.join(" · ")).weak());
            } else {
                ui.label(RichText::new(&cells[0]).strong());
                let rest: Vec<&str> = cells[1..].iter().map(String::as_str).filter(|c| !c.is_empty()).collect();
                if !rest.is_empty() {
                    rows += 1;
                    ui.indent(("guide_row", rows), |ui| ui.label(rest.join(" · ")));
                }
            }
        } else if let Some(item) = list_item(t) {
            // the item goes on over the lines that follow it, until a blank line or the next item
            flush(ui, &mut para);
            para = item;
        } else {
            if !para.is_empty() {
                para.push(' ');
            }
            para.push_str(t);
        }
    }
    flush(ui, &mut para);
    if let Some(c) = code {
        ui.label(RichText::new(c.trim_end()).monospace());
    }
}

/// The packaged HTML guide next to Studio, when there is one (`documentation/user-guide.html`).
fn packaged_guide() -> Option<std::path::PathBuf> {
    let p = std::env::current_exe().ok()?.parent()?.join("documentation").join("user-guide.html");
    p.exists().then_some(p)
}

/// The user guide or a tutorial in a window, at a section.
#[derive(Default)]
pub struct GuideWindow {
    pub open: bool,
    /// The tutorial shown (a place in [`TUTORIALS`]); None for the user guide.
    tutorial: Option<usize>,
    /// The section shown: its heading's anchor; "" for the whole text.
    section: String,
    raise: bool,
}

/// What a click in the window asked for.
enum Go {
    Section(String),
    /// Read the user guide (None) or a tutorial instead, from its start.
    Doc(Option<usize>),
}

impl GuideWindow {
    /// Open the guide at the section with this anchor ("" for the whole guide).
    pub fn open_at(&mut self, anchor: &str) {
        self.open = true;
        self.tutorial = None;
        self.section = anchor.to_string();
        self.raise = true;
    }

    /// Open tutorial `k` (a place in [`TUTORIALS`]) at its start.
    pub fn open_tutorial(&mut self, k: usize) {
        self.open = true;
        self.tutorial = Some(k.min(TUTORIALS.len() - 1));
        self.section.clear();
        self.raise = true;
    }

    pub fn show(&mut self, ctx: &egui::Context, app_icon: egui::TextureId) {
        if !self.open {
            return;
        }
        let tutorial = self.tutorial;
        let (text, heads) = match tutorial {
            Some(k) => (TUTORIALS[k].text, doc_headings(Some(k))),
            None => (GUIDE, doc_headings(None)),
        };
        let name = |k: usize| format!("Tutorial {k}: {}", TUTORIALS[k].title());
        let mut open = self.open;
        let mut go = None;
        let title = tutorial.map_or("User guide".to_string(), |k| format!("Tutorial {k}"));
        let shown = egui::Window::new(title).id(egui::Id::unique("guide window")).open(&mut open).default_pos([160.0, 140.0]).default_size([600.0, 520.0]).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.image((app_icon, egui::vec2(20.0, 20.0)));
                egui::ComboBox::from_id_salt("guide_doc").width(372.0).selected_text(tutorial.map_or("User guide".to_string(), name)).show_ui(ui, |ui| {
                    if ui.selectable_label(tutorial.is_none(), "User guide").on_hover_text("Every setting, one by one").clicked() {
                        go = Some(Go::Doc(None));
                    }
                    for k in 0..TUTORIALS.len() {
                        if ui.selectable_label(tutorial == Some(k), name(k)).on_hover_text("A lesson that does one case from the start, step by step").clicked() {
                            go = Some(Go::Doc(Some(k)));
                        }
                    }
                });
                match tutorial {
                    Some(k) => {
                        if ui.button("Pictures online").on_hover_text("This tutorial with its pictures, in your browser (the window here has the words only)").clicked() {
                            ui.ctx().open_url(egui::OpenUrl::new_tab(TUTORIALS[k].url()));
                        }
                    }
                    None => {
                        if let Some(p) = packaged_guide() {
                            if ui.button("Open in browser").on_hover_text("The whole guide with its pictures").clicked() {
                                crate::app::open_in_browser(&p);
                            }
                        }
                    }
                }
            });
            ui.horizontal(|ui| {
                let whole = if tutorial.is_some() { "The whole tutorial" } else { "The whole guide" };
                let now = heads.iter().find(|h| h.anchor == self.section).map_or(whole, |h| h.title.as_str());
                egui::ComboBox::from_id_salt(("guide_section", tutorial)).width(400.0).selected_text(plain(now)).show_ui(ui, |ui| {
                    if ui.selectable_label(self.section.is_empty(), whole).clicked() {
                        go = Some(Go::Section(String::new()));
                    }
                    for h in heads.iter().filter(|h| (2..=4).contains(&h.level)) {
                        let text = format!("{}{}", "    ".repeat(h.level - 2), plain(&h.title));
                        if ui.selectable_label(h.anchor == self.section, text).clicked() {
                            go = Some(Go::Section(h.anchor.clone()));
                        }
                    }
                });
            });
            ui.separator();
            egui::ScrollArea::vertical().id_salt(("guide", tutorial, &self.section)).auto_shrink([false, false]).show(ui, |ui| {
                render(ui, &section(text, heads, &self.section));
            });
        });
        if let Some(r) = shown.filter(|_| std::mem::take(&mut self.raise)) {
            ctx.move_to_top(r.response.layer_id);
        }
        match go {
            Some(Go::Section(a)) => self.section = a,
            Some(Go::Doc(Some(k))) => self.open_tutorial(k),
            Some(Go::Doc(None)) => self.open_at(""),
            None => {}
        }
        self.open = open;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setuptree::SetupNode;

    #[test]
    fn every_read_more_opens_a_section_of_the_guide_studio_has() {
        let heads = headings(GUIDE);
        for (term, a) in fluidcraft_api::glossary::GUIDE {
            assert!(heads.iter().any(|h| h.anchor == *a), "no section #{a} for {term}");
        }
        let undo = section(GUIDE, &heads, "undo-and-redo");
        assert!(undo[0].starts_with("####") && undo[0].contains("Undo and redo"), "{undo:?}");
        assert!(undo.iter().skip(1).all(|l| !l.starts_with("####")), "the section ends at the next heading");
        assert_eq!(section(GUIDE, &heads, "no-such-section").len(), GUIDE.lines().count(), "the whole guide");
        // a heading inside a code block is not one
        assert!(heads.iter().all(|h| !h.title.starts_with("Optional")), "{heads:?}");
        assert_eq!(anchor("Help: F1 and the glossary"), "help-f1-and-the-glossary");
    }

    #[test]
    fn the_names_of_the_program_are_marked_in_a_line() {
        let s = spans("Pick **Wind tunnel**, then `car.stl` and *carefully* 2 * U_inf");
        let at = |i: usize| (s[i].text.as_str(), s[i].bold, s[i].code, s[i].italic);
        assert_eq!(s.len(), 7, "{s:?}");
        assert_eq!(at(0), ("Pick ", false, false, false));
        assert_eq!(at(1), ("Wind tunnel", true, false, false));
        assert_eq!(at(3), ("car.stl", false, true, false));
        assert_eq!(at(5), ("carefully", false, false, true));
        assert_eq!(at(6), (" 2 * U_inf", false, false, false));
        // a link is its words; a star in code is a star
        let l = spans("see [Parameters](#parameters-and-expressions) and `a*b*c`");
        assert_eq!(l.iter().map(|x| x.text.as_str()).collect::<String>(), "see Parameters and a*b*c");
        // the words of every line of the guide and the tutorials are plain's
        for text in std::iter::once(GUIDE).chain(TUTORIALS.iter().map(|t| t.text)) {
            for line in text.lines().filter(|l| !l.trim_start().starts_with("```")) {
                let words: String = spans(line).iter().map(|x| x.text.as_str()).collect();
                assert_eq!(words, plain(line), "{line}");
            }
        }
    }

    #[test]
    fn a_list_item_is_drawn_with_its_marker() {
        assert_eq!(list_item("- a thing").as_deref(), Some("•  a thing"));
        assert_eq!(list_item("* a thing").as_deref(), Some("•  a thing"));
        assert_eq!(list_item("12. Press **Run**").as_deref(), Some("12.  Press **Run**"));
        // not items: a decimal number, a bold word, a product, a minus sign, a bare number
        for t in ["1.97 m² is the frontal area", "**Bold** word", "2 * U_inf", "30 m/s at 868 rpm", "-1 is not an item", "1.", "2000. "] {
            assert_eq!(list_item(t), None, "{t}");
        }
    }

    #[test]
    fn the_tutorials_open_in_the_window_with_a_title_and_sections() {
        let readme = include_str!("../../docs/tutorials/README.md");
        for (k, t) in TUTORIALS.iter().enumerate() {
            let heads = doc_headings(Some(k));
            assert!(heads[0].level == 1 && heads[0].title.starts_with(&format!("Tutorial {k}: ")), "{k}: {:?}", heads[0]);
            assert!(!t.title().is_empty() && !t.title().starts_with("Tutorial"), "{}", t.title());
            assert!(heads.iter().filter(|h| h.level == 2).count() >= 3, "tutorial {k} has its steps as sections");
            for h in heads {
                assert!(!section(t.text, heads, &h.anchor).is_empty());
            }
            // the online version has the file's name, and the tutorials' own list names it
            assert!(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/tutorials").join(t.file).exists());
            assert!(readme.contains(t.file), "{} is not in docs/tutorials/README.md", t.file);
            assert!(t.url().ends_with(t.file));
        }
        assert_eq!(TUTORIALS[0].title(), "Your first run in 10 minutes");
        // the guide's own headings are not the tutorials'
        assert!(doc_headings(None).iter().any(|h| h.anchor == "undo-and-redo"));
        assert!(doc_headings(Some(0)).iter().all(|h| h.anchor != "undo-and-redo"));
    }

    #[test]
    fn the_guide_and_the_tutorials_draw() {
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(700.0, 600.0));
        let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| {
            for text in std::iter::once(GUIDE).chain(TUTORIALS.iter().map(|t| t.text)) {
                let lines: Vec<&str> = text.lines().collect();
                render(ui, &lines);
            }
        });
        out.textures_delta.clear();
    }

    #[test]
    fn markdown_marks_go() {
        assert_eq!(plain("see [Parameters](#parameters-and-expressions) and **Read more**"), "see Parameters and Read more");
        assert_eq!(plain("combined with *or* (any one) or `2 * U_inf`"), "combined with or (any one) or 2 * U_inf");
        assert_eq!(plain("[x] not a link"), "[x] not a link");
    }

    #[test]
    fn f1_explains_the_kind_of_node() {
        let c = Case::default();
        assert_eq!(node_term(&NodeId::obj(Kind::Report, "Drag force"), &c).unwrap().term, "Report");
        assert_eq!(node_term(&NodeId::obj(Kind::Monitor, "Force monitor"), &c).unwrap().term, "Plot");
        assert_eq!(node_term(&NodeId::Solver, &c).unwrap().term, "Solver");
        assert_eq!(node_term(&NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Inlet".into())), &c).map(|t| t.term), glossary::lookup("Velocity inlet").map(|t| t.term));
        assert!(node_term(&NodeId::RenderTest, &c).is_none());
    }

    #[test]
    fn f1_finds_the_word_under_the_mouse_or_of_the_field_being_typed_in() {
        let ctx = egui::Context::default();
        let c = Case::default();
        let mut text = String::new();
        let here = |events: Vec<egui::Event>, text: &mut String| {
            let mut found = None;
            let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(600.0, 300.0));
            let out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| {
                egui::Grid::new("g").num_columns(2).show(ui, |ui| {
                    crate::app::field(ui, "Speed");
                    ui.text_edit_singleline(text);
                    ui.end_row();
                    crate::app::field(ui, "Density");
                    ui.label("1.2 kg/m³");
                    ui.end_row();
                });
                found = term_here(ui.ctx(), &c).map(|t| t.term);
            });
            out.drop_without_applying_deltas();
            found
        };
        assert_eq!(here(vec![], &mut text), None, "nothing under the mouse, nothing typed in");
        // the mouse over the second field's name
        here(vec![egui::Event::PointerMoved(egui::pos2(10.0, 30.0))], &mut text);
        let over = here(vec![], &mut text);
        assert_eq!(over, glossary::lookup("Density").map(|t| t.term));
        // typing in the first field, the mouse away
        let click = |pressed| egui::Event::PointerButton { pos: egui::pos2(150.0, 10.0), button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        here(vec![egui::Event::PointerMoved(egui::pos2(150.0, 10.0))], &mut text);
        here(vec![click(true)], &mut text);
        here(vec![click(false)], &mut text);
        here(vec![egui::Event::PointerMoved(egui::pos2(500.0, 250.0))], &mut text);
        assert!(ctx.memory(|m| m.focused()).is_some(), "the text field has the keyboard");
        assert_eq!(here(vec![], &mut text), glossary::lookup("Speed").map(|t| t.term));
        assert_eq!(glossary::lookup("Speed").unwrap().term, "Velocity");
    }
}
