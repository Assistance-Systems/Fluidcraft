// SPDX-License-Identifier: AGPL-3.0-or-later
//! Help in Studio. F1 opens the Glossary at the word under the mouse (a field's name or a node of
//! the tree), else at the field being typed in, else at the node selected in the tree; Help >
//! What is this? does the same for the selected node. A glossary entry the user guide says more
//! about has Read more, which shows the guide's section in a window: the guide is built into
//! Studio, so it is there without a network or a browser. Its links work there too: to another
//! section or a tutorial in the window, to anything else in the browser.

use crate::tree::NodeId;
use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, Kind};
use fluidcraft_api::glossary::{self, Term};
use std::sync::OnceLock;

/// The user guide (docs/user-guide.md), as Studio was built with it.
pub const GUIDE: &str = include_str!("../../docs/user-guide.md");

/// Where the documents are on the web, by their place in the repository.
const ONLINE: &str = "https://github.com/Assistance-Systems/Fluidcraft/blob/main/";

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
        format!("{ONLINE}docs/tutorials/{}", self.file)
    }
}

/// The tutorials, in the order of their numbers (the number in a tutorial's title is its place
/// in the list).
pub const TUTORIALS: [Tutorial; 5] = [
    Tutorial { file: "00-first-run.md", text: include_str!("../../docs/tutorials/00-first-run.md") },
    Tutorial { file: "01-car-drag-per-part.md", text: include_str!("../../docs/tutorials/01-car-drag-per-part.md") },
    Tutorial { file: "02-wing-section-2d.md", text: include_str!("../../docs/tutorials/02-wing-section-2d.md") },
    Tutorial { file: "03-pipe-bend.md", text: include_str!("../../docs/tutorials/03-pipe-bend.md") },
    Tutorial { file: "04-heat-sink.md", text: include_str!("../../docs/tutorials/04-heat-sink.md") },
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

/// The words and the address of the link `s` begins with, `[words](address)`. None where it begins
/// with anything else.
fn link(s: &str) -> Option<(&str, &str)> {
    let mut open = 0;
    // the bracket that closes the first one: the words may hold others
    let (close, _) = s.char_indices().filter(|_| s.starts_with('[')).find(|(_, c)| {
        open += i32::from(*c == '[') - i32::from(*c == ']');
        open == 0
    })?;
    let address = s[close + 1..].strip_prefix('(')?;
    Some((&s[1..close], &address[..address.find(')')?]))
}

/// A line of markdown in pieces: its words, and with those of a link the address. What stands in
/// `code` is as it is: a command there has brackets of its own.
fn links(s: &str) -> Vec<(&str, Option<&str>)> {
    let (mut out, mut rest) = (vec![], s);
    while let Some(i) = rest.find(['[', '`']) {
        let (before, mark) = rest.split_at(i);
        out.push((before, None));
        let len = if let Some((words, address)) = link(mark) {
            out.push((words, Some(address)));
            words.len() + address.len() + "[]()".len()
        } else {
            // a piece of code, to the mark that closes it; else the sign alone
            let len = mark[1..].find('`').filter(|_| mark.starts_with('`')).map_or(1, |k| k + 2);
            out.push((&mark[..len], None));
            len
        };
        rest = &mark[len..];
    }
    out.push((rest, None));
    out
}

/// Markdown's marks taken out of a line of text: links keep their words, and `**`, `*` (around
/// words) and backticks go.
pub fn plain(s: &str) -> String {
    let words: String = links(s).iter().map(|(w, _)| *w).collect();
    let out = words.replace("**", "").replace('`', "");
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
    /// The address, for the words of a link.
    link: Option<String>,
}

/// A line of markdown as runs of text: `**bold**` (a name in the program), `*italic*` and `code`
/// marked, links as their words with the address. The words are [`plain`]'s.
fn spans(s: &str) -> Vec<Span> {
    let (mut c, mut address): (Vec<char>, Vec<Option<&str>>) = (vec![], vec![]);
    for (words, to) in links(s) {
        c.extend(words.chars());
        address.resize(c.len(), to);
    }
    // a * between words (2 * U_inf) is a star; one that opens or closes an *emphasis* is a mark
    let gap = |x: Option<&char>| x.is_none_or(|c| c.is_whitespace() || c.is_ascii_punctuation());
    let (mut out, mut now) = (vec![], Span::default());
    let mut i = 0;
    let flush = |out: &mut Vec<Span>, now: &mut Span| {
        if !now.text.is_empty() {
            let marks = Span { text: String::new(), ..now.clone() };
            out.push(std::mem::replace(now, marks));
        }
    };
    while i < c.len() {
        let (before, after) = (i.checked_sub(1).and_then(|j| c.get(j)), c.get(i + 1));
        if address[i] != now.link.as_deref() {
            flush(&mut out, &mut now);
            now.link = address[i].map(String::from);
        }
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

/// Where a link in the guide or a tutorial leads.
#[derive(Clone, Debug, PartialEq)]
enum To {
    /// The user guide (None) or a tutorial, at the section with this anchor ("" for its start):
    /// the window here shows it.
    Here(Option<usize>, String),
    /// Another document, by its place in the repository, and the anchor in it.
    Document(String, String),
    /// A page of others.
    Web(String),
}

impl To {
    /// Where `address` leads from the user guide (None) or from a tutorial. The documents name
    /// each other from the folder they are in.
    fn of(from: Option<usize>, address: &str) -> To {
        if address.contains("://") {
            return To::Web(address.to_string());
        }
        let (path, anchor) = address.split_once('#').unwrap_or((address, ""));
        if path.is_empty() {
            return To::Here(from, anchor.to_string());
        }
        let mut place = if from.is_some() { vec!["docs", "tutorials"] } else { vec!["docs"] };
        for step in path.split('/') {
            if step == ".." {
                place.pop();
            } else {
                place.push(step);
            }
        }
        let file = place.join("/");
        let tutorial = TUTORIALS.iter().position(|t| file.strip_prefix("docs/tutorials/") == Some(t.file));
        if file == "docs/user-guide.md" || tutorial.is_some() {
            To::Here(tutorial, anchor.to_string())
        } else {
            To::Document(file, anchor.to_string())
        }
    }

    /// What the mouse over the link says.
    fn tip(&self) -> String {
        match self {
            To::Here(doc, anchor) => {
                let name = doc.map_or("User guide".to_string(), tutorial_name);
                match doc_headings(*doc).iter().find(|h| h.anchor == *anchor && h.level > 1) {
                    Some(h) => format!("{name}: {}", plain(&h.title)),
                    None => name,
                }
            }
            To::Document(file, _) => format!("{file}, in your browser"),
            To::Web(address) => format!("{address}, in your browser"),
        }
    }

    /// Open a document or a page of others in the browser: the one that came with the program
    /// where there is one, which is of the same version, else the one on the web.
    fn browse(&self, ctx: &egui::Context) {
        let address = match self {
            To::Here(..) => return,
            To::Web(address) => address.clone(),
            To::Document(file, anchor) => {
                let page = match file.as_str() {
                    "VALIDATION.md" => Some("validation/report.html".to_string()),
                    f => f.strip_prefix("docs/").and_then(|f| f.strip_suffix(".md")).map(|f| format!("{f}.html")),
                };
                if let Some(p) = page.and_then(|p| packaged(&p)) {
                    return crate::app::open_in_browser(&p);
                }
                format!("{ONLINE}{file}{}{anchor}", if anchor.is_empty() { "" } else { "#" })
            }
        };
        ctx.open_url(egui::OpenUrl::new_tab(address));
    }
}

/// Runs of text as the text of a label: the names of the program (`**bold**`) bright, `code` in
/// the code font, `*italic*` slanted, links underlined.
fn rich(ui: &egui::Ui, spans: &[Span]) -> egui::text::LayoutJob {
    let body = egui::TextStyle::Body.resolve(ui.style());
    let v = ui.visuals();
    let mut job = egui::text::LayoutJob::default();
    for sp in spans {
        let color = match (&sp.link, sp.bold) {
            (Some(_), _) => v.hyperlink_color,
            (None, true) => v.strong_text_color(),
            (None, false) => v.text_color(),
        };
        let format = egui::TextFormat {
            font_id: if sp.code { egui::FontId::monospace(body.size) } else { body.clone() },
            color,
            italics: sp.italic,
            underline: if sp.link.is_some() { egui::Stroke::new(1.0, color) } else { egui::Stroke::NONE },
            background: if sp.code { v.code_bg_color } else { egui::Color32::TRANSPARENT },
            ..Default::default()
        };
        job.append(&sp.text, 0.0, format);
    }
    job
}

/// The character at a place in a text (from the text's own corner). None beside the words.
fn char_at(text: &egui::Galley, at: egui::Vec2) -> Option<usize> {
    let mut before = 0;
    for row in &text.rows {
        let r = row.rect();
        if (r.min.y..r.max.y).contains(&at.y) {
            let x = at.x - r.min.x;
            return row.glyphs.iter().position(|g| (g.pos.x..g.pos.x + g.advance_width).contains(&x)).map(|i| before + i);
        }
        before += row.glyphs.len() + usize::from(row.ends_with_newline);
    }
    None
}

/// Draw runs of text of the user guide (None) or a tutorial as one label. Returns where the link
/// clicked in it leads.
fn text(ui: &mut egui::Ui, spans: &[Span], from: Option<usize>) -> Option<To> {
    let mut job = rich(ui, spans);
    job.wrap.max_width = ui.available_width();
    let words = ui.fonts_mut(|f| f.layout_job(job));
    let r = ui.add(egui::Label::new(words.clone()).selectable(true));
    let at = char_at(&words, r.hover_pos()? - r.rect.min)?;
    let mut end = 0;
    let under = spans.iter().find(|s| {
        end += s.text.chars().count();
        at < end
    })?;
    let to = To::of(from, under.link.as_deref()?);
    ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
    r.on_hover_text_at_pointer(to.tip()).clicked().then_some(to)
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

/// Draw markdown lines of the user guide (None) or a tutorial: headings, paragraphs, lists, tables
/// (a row per entry) and code; of a picture, what it shows (the pages in the browser have them).
/// Returns where the link clicked leads.
fn render(ui: &mut egui::Ui, lines: &[&str], from: Option<usize>) -> Option<To> {
    let mut para = String::new();
    let mut code: Option<String> = None;
    let mut clicked = None;
    let flush = |ui: &mut egui::Ui, para: &mut String, clicked: &mut Option<To>| {
        if !para.is_empty() {
            *clicked = text(ui, &spans(para), from).or(clicked.take());
            para.clear();
        }
    };
    let mut header = true;
    let mut rows = 0;
    for l in lines {
        let t = l.trim();
        if t.starts_with("```") {
            flush(ui, &mut para, &mut clicked);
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
            flush(ui, &mut para, &mut clicked);
            ui.add_space(4.0);
        } else if t.starts_with('#') {
            flush(ui, &mut para, &mut clicked);
            let level = t.chars().take_while(|c| *c == '#').count();
            let title = plain(t[level..].trim());
            ui.add_space(4.0);
            ui.label(match level {
                1 | 2 => RichText::new(title).heading(),
                3 => RichText::new(title).strong().size(16.0),
                _ => RichText::new(title).strong(),
            });
        } else if t.starts_with("<a href=") && t.contains("site/assets/fluidcraft.svg") {
            // Studio draws the guide's icon in the window's first row
        } else if let Some((about, _)) = t.strip_prefix('!').and_then(link) {
            flush(ui, &mut para, &mut clicked);
            ui.label(RichText::new(format!("Picture: {}", plain(about))).weak().italics());
        } else if t.starts_with('|') {
            flush(ui, &mut para, &mut clicked);
            let cells: Vec<&str> = t.trim_matches('|').split('|').map(str::trim).collect();
            if cells.iter().all(|c| c.chars().all(|ch| matches!(ch, '-' | ':' | ' '))) {
                continue;
            }
            if std::mem::take(&mut header) {
                let names: Vec<String> = cells.iter().map(|c| plain(c)).collect();
                ui.label(RichText::new(names.join(" · ")).weak());
            } else {
                let mut entry = spans(cells[0]);
                entry.iter_mut().for_each(|s| s.bold = true);
                clicked = text(ui, &entry, from).or(clicked);
                let mut rest: Vec<Span> = vec![];
                for c in cells[1..].iter().filter(|c| !c.is_empty()) {
                    if !rest.is_empty() {
                        rest.push(Span { text: " · ".to_string(), ..Span::default() });
                    }
                    rest.extend(spans(c));
                }
                if !rest.is_empty() {
                    rows += 1;
                    let here = ui.indent(("guide_row", rows), |ui| text(ui, &rest, from)).inner;
                    clicked = here.or(clicked);
                }
            }
        } else if let Some(item) = list_item(t) {
            // the item goes on over the lines that follow it, until a blank line or the next item
            flush(ui, &mut para, &mut clicked);
            para = item;
        } else {
            if !para.is_empty() {
                para.push(' ');
            }
            para.push_str(t);
        }
    }
    flush(ui, &mut para, &mut clicked);
    if let Some(c) = code {
        ui.label(RichText::new(c.trim_end()).monospace());
    }
    clicked
}

/// A page of the documentation that came with the program, when there is one beside Studio
/// (`documentation/<page>`).
fn packaged(page: &str) -> Option<std::path::PathBuf> {
    let p = std::env::current_exe().ok()?.parent()?.join("documentation").join(page);
    p.exists().then_some(p)
}

/// The name of tutorial `k` in lists: "Tutorial 1: A car in the wind tunnel".
fn tutorial_name(k: usize) -> String {
    format!("Tutorial {k}: {}", TUTORIALS[k].title())
}

/// The user guide or a tutorial in a window, at a section.
#[derive(Default)]
pub struct GuideWindow {
    pub open: bool,
    /// The tutorial shown (a place in [`TUTORIALS`]); None for the user guide.
    tutorial: Option<usize>,
    /// The section shown: its heading's anchor; "" for the whole text.
    section: String,
    /// What was read before, the last one last: a tutorial or the guide, and the section.
    before: Vec<(Option<usize>, String)>,
    raise: bool,
}

impl GuideWindow {
    /// Open the guide at the section with this anchor ("" for the whole guide).
    pub fn open_at(&mut self, anchor: &str) {
        self.read(None, anchor);
        self.raise = true;
    }

    /// Open tutorial `k` (a place in [`TUTORIALS`]) at its start.
    pub fn open_tutorial(&mut self, k: usize) {
        self.read(Some(k.min(TUTORIALS.len() - 1)), "");
        self.raise = true;
    }

    /// Show the guide (None) or a tutorial at a section, and keep what was read until now for *Back*.
    fn read(&mut self, tutorial: Option<usize>, anchor: &str) {
        if !std::mem::replace(&mut self.open, true) {
            self.before.clear();
        } else if self.tutorial != tutorial || self.section != anchor {
            self.before.push((self.tutorial, std::mem::take(&mut self.section)));
        }
        self.tutorial = tutorial;
        self.section = anchor.to_string();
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
        let mut open = self.open;
        let (mut go, mut back) = (None, false);
        let title = tutorial.map_or("User guide".to_string(), |k| format!("Tutorial {k}"));
        let shown = egui::Window::new(title).id(egui::Id::unique("guide window")).open(&mut open).default_pos([160.0, 140.0]).default_size([600.0, 520.0]).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.image((app_icon, egui::vec2(20.0, 20.0)));
                egui::ComboBox::from_id_salt("guide_doc").width(372.0).selected_text(tutorial.map_or("User guide".to_string(), tutorial_name)).show_ui(ui, |ui| {
                    if ui.selectable_label(tutorial.is_none(), "User guide").on_hover_text("Every setting, one by one").clicked() {
                        go = Some(To::Here(None, String::new()));
                    }
                    for k in 0..TUTORIALS.len() {
                        if ui.selectable_label(tutorial == Some(k), tutorial_name(k)).on_hover_text("A lesson that does one case from the start, step by step").clicked() {
                            go = Some(To::Here(Some(k), String::new()));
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
                        if let Some(p) = packaged("user-guide.html") {
                            if ui.button("Open in browser").on_hover_text("The whole guide with its pictures").clicked() {
                                crate::app::open_in_browser(&p);
                            }
                        }
                    }
                }
            });
            ui.horizontal(|ui| {
                back = ui.add_enabled(!self.before.is_empty(), egui::Button::new("Back")).on_hover_text("What you read before, in this window").clicked();
                let whole = if tutorial.is_some() { "The whole tutorial" } else { "The whole guide" };
                let now = heads.iter().find(|h| h.anchor == self.section).map_or(whole, |h| h.title.as_str());
                egui::ComboBox::from_id_salt(("guide_section", tutorial)).width(400.0).selected_text(plain(now)).show_ui(ui, |ui| {
                    if ui.selectable_label(self.section.is_empty(), whole).clicked() {
                        go = Some(To::Here(tutorial, String::new()));
                    }
                    for h in heads.iter().filter(|h| (2..=4).contains(&h.level)) {
                        let text = format!("{}{}", "    ".repeat(h.level - 2), plain(&h.title));
                        if ui.selectable_label(h.anchor == self.section, text).clicked() {
                            go = Some(To::Here(tutorial, h.anchor.clone()));
                        }
                    }
                });
            });
            ui.separator();
            egui::ScrollArea::vertical().id_salt(("guide", tutorial, &self.section)).auto_shrink([false, false]).show(ui, |ui| {
                if let Some(to) = render(ui, &section(text, heads, &self.section), tutorial) {
                    go = Some(to);
                }
            });
        });
        if let Some(r) = shown.filter(|_| std::mem::take(&mut self.raise)) {
            ctx.move_to_top(r.response.layer_id);
        }
        match go {
            Some(To::Here(tutorial, anchor)) => self.read(tutorial, &anchor),
            Some(to) => to.browse(ctx),
            None if back => (self.tutorial, self.section) = self.before.pop().unwrap_or_default(),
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
    fn a_command_in_the_text_is_shown_as_it_is_written() {
        // the brackets of a command are no link's, also where a link follows
        let line = "press `study.start {\"parameters\": [{\"key\": \"speed\"}]}`: see [AI agents](../ai-agents.md).";
        assert_eq!(plain(line), "press study.start {\"parameters\": [{\"key\": \"speed\"}]}: see AI agents.");
        let s = spans(line);
        assert_eq!(s.iter().map(|x| x.text.as_str()).collect::<String>(), plain(line));
        assert!(s[1].code && s[1].text.contains("[{"), "{s:?}");
        let words: Vec<_> = s.iter().filter_map(|x| Some((x.text.as_str(), x.link.as_deref()?))).collect();
        assert_eq!(words, [("AI agents", "../ai-agents.md")]);
        // brackets that are no link's, a link whose words have brackets, a mark nothing closes
        assert_eq!(plain("[x] is none, [y](#z) is one"), "[x] is none, y is one");
        assert_eq!(links("see [the `[tunnel]` table](#t)")[1], ("the `[tunnel]` table", Some("#t")));
        assert_eq!(links("a ` and [b](#c)").iter().filter_map(|(_, a)| *a).collect::<Vec<_>>(), ["#c"]);
    }

    /// A text's lines outside code blocks as one line, so that a link over two lines is one.
    fn as_one(text: &str) -> String {
        let mut code = false;
        let words = text.lines().filter(|l| {
            let fence = l.trim_start().starts_with("```");
            code ^= fence;
            !code && !fence
        });
        words.collect::<Vec<_>>().join(" ")
    }

    #[test]
    fn every_link_leads_to_a_section_or_a_document_there_is() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        for (from, text) in std::iter::once((None, GUIDE)).chain(TUTORIALS.iter().enumerate().map(|(k, t)| (Some(k), t.text))) {
            let words = as_one(text);
            let found: Vec<&str> = links(&words).iter().filter_map(|(_, a)| *a).collect();
            assert_eq!(found.len(), words.matches("](").count(), "{from:?}: a link that is not read as one");
            for a in found {
                match To::of(from, a) {
                    To::Here(doc, anchor) => {
                        assert!(anchor.is_empty() || doc_headings(doc).iter().any(|h| h.anchor == anchor), "{from:?}: {a}");
                    }
                    To::Document(file, _) => assert!(root.join(&file).exists(), "{from:?}: {a} is {file}"),
                    To::Web(address) => assert!(address.starts_with("https://"), "{from:?}: {a}"),
                }
            }
        }
        // from the folder each document is in
        let here = |doc: Option<usize>, a: &str| To::Here(doc, a.to_string());
        let there = |file: &str, a: &str| To::Document(file.to_string(), a.to_string());
        assert_eq!(To::of(None, "#undo-and-redo"), here(None, "undo-and-redo"));
        assert_eq!(To::of(None, "tutorials/02-wing-section-2d.md"), here(Some(2), ""));
        assert_eq!(To::of(None, "models/wind-comfort.md#wind"), there("docs/models/wind-comfort.md", "wind"));
        assert_eq!(To::of(Some(1), "../user-guide.md#undo-and-redo"), here(None, "undo-and-redo"));
        assert_eq!(To::of(Some(0), "01-car-drag-per-part.md"), here(Some(1), ""));
        assert_eq!(To::of(Some(0), "../../VALIDATION.md"), there("VALIDATION.md", ""));
        assert_eq!(here(None, "undo-and-redo").tip(), "User guide: Undo and redo");
        assert_eq!(here(Some(2), "").tip(), tutorial_name(2));
    }

    #[test]
    fn a_click_on_a_link_leads_on_and_back_leads_back() {
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(700.0, 600.0));
        let frame = |lines: &[&str], events: Vec<egui::Event>| {
            let mut to = None;
            let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| to = render(ui, lines, Some(0)));
            out.textures_delta.clear();
            to
        };
        // where clicks along a line of the window lead, one every 6 points
        let clicks = |lines: &[&str], y: f32| -> Vec<Option<To>> {
            frame(lines, vec![]);
            let at = |k: i32| {
                let pos = egui::pos2(3.0 + 6.0 * k as f32, y);
                let button = |pressed| egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
                frame(lines, vec![egui::Event::PointerMoved(pos)]);
                frame(lines, vec![button(true)]);
                frame(lines, vec![button(false)])
            };
            (0..60).map(at).collect()
        };
        let next = To::Here(Some(1), String::new());
        let led = clicks(&["Then read [the next one](01-car-drag-per-part.md), or not."], 12.0);
        let first = led.iter().position(Option::is_some).expect("a click on the link leads on");
        let on = led.iter().flatten().count();
        assert!(first > 5 && (8..30).contains(&on), "{first} {on}");
        assert!(led.iter().flatten().all(|t| *t == next), "{led:?}");
        assert!(led[first..first + on].iter().all(Option::is_some) && led[first + on..].iter().all(Option::is_none), "only the link's own words");
        // in an entry of a table too
        let table = ["| Step | What |", "|---|---|", "| One | read [the next one](01-car-drag-per-part.md) |"];
        let led = (1..12).flat_map(|k| clicks(&table, 8.0 * k as f32)).flatten().collect::<Vec<_>>();
        assert!(!led.is_empty() && led.iter().all(|t| *t == next), "{led:?}");

        let mut w = GuideWindow::default();
        w.open_at("undo-and-redo");
        assert!(w.open && w.before.is_empty());
        w.read(Some(1), "");
        w.read(Some(1), "");
        assert_eq!(w.before, [(None, "undo-and-redo".to_string())], "the same text again is no step");
        w.open = false;
        w.open_tutorial(2);
        assert!(w.before.is_empty(), "a window opened again starts afresh");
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
                assert_eq!(render(ui, &lines, None), None, "nothing was clicked");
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
