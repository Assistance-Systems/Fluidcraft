// SPDX-License-Identifier: AGPL-3.0-or-later
//! `cargo xtask docs --out <dir>`: the user documentation and the generated parts of the
//! Windows package, built from the files that also drive the validation suite, so the two
//! cannot drift apart.
//!
//! Writes into `<dir>`:
//!
//! * `documentation/index.html`: start page (package layout, where to begin)
//! * `documentation/user-guide.html`: the user guide (docs/user-guide.md), and a page for each
//!   of the other guides in [`PAGES`] (AI agents, the comparison with other CFD programs)
//! * `documentation/validation/index.html`: how FluidCraft is validated, the case table
//! * `documentation/validation/<id>.html`: one page per case: what it tests, reference data and
//!   source, set-up and results (the case README and its section of VALIDATION.md), acceptance
//!   criteria, how to run it
//! * `documentation/validation/report.html`: the whole validation report (VALIDATION.md)
//! * `documentation/assets/`: brand assets shared with Studio and the website
//! * `documentation/images/`: the pictures those pages use
//! * `validation/<id>/`: one folder per case a user can run with fluidcraft.exe (`[[user]]` in
//!   case.toml): a .bat per run and a README.txt
//! * `tests/Quick test*.bat`: the quick-tier runs of the suite that fluidcraft.exe can do, with
//!   a pass/fail summary and exit status; `--no-pause` runs unattended
//!
//! See packaging/README.md for the package layout.

use crate::case::{self, Case, RunnerKind, Status, Tier};
use pulldown_cmark::{html, CowStr, Event, HeadingLevel, Options, Parser, Tag, TagEnd};
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

const REPO_URL: &str = "https://github.com/Assistance-Systems/fluidcraft/blob/main/";
const FAVICON: &str = "assets/app-16.svg";
const WORDMARK: &str = "assets/fluidcraft.svg";

/// The guides written as one page each: (markdown file in the repository, page, title). Links to
/// the markdown file from any other page go to its page.
const PAGES: [(&str, &str, &str); 4] = [
    ("docs/user-guide.md", "user-guide.html", "User guide"),
    ("docs/ai-agents.md", "ai-agents.html", "AI agents (MCP)"),
    ("docs/comparison.md", "comparison.html", "How FluidCraft compares"),
    ("docs/openfoam-benchmark.md", "openfoam-benchmark.html", "FluidCraft against OpenFOAM"),
];

pub fn main(args: &[String]) -> Result<bool, String> {
    let out = PathBuf::from(crate::opt(args, "--out").unwrap_or("target/package-docs"));
    // <dir>/validation and <dir>/documentation are deleted and written anew: never in a source tree
    if out.join("Cargo.toml").exists() {
        return Err(format!("{} is a source tree; give --out a folder of its own (the package stage, target/package-docs)", out.display()));
    }
    let version = crate::opt(args, "--version").map(String::from).unwrap_or_else(workspace_version);
    let cases = case::load_all()?;
    if let Some(c) = cases.iter().find(|c| c.problem.is_some()) {
        return Err(c.problem.clone().unwrap());
    }
    let mut site = Site { root: crate::root(), out: out.clone(), images: BTreeMap::new(), version };
    let docs = out.join("documentation");
    let _ = fs::remove_dir_all(&docs);
    let _ = fs::remove_dir_all(out.join("validation"));
    mkdir(&docs.join("validation"))?;

    site.write_start_page(&cases)?;
    for (src, page, title) in PAGES {
        let md = read(&site.root.join(src))?;
        let body = site.markdown(&md, Path::new("docs"), "", 1);
        site.page(page, title, &body)?;
    }
    let report = read(&site.root.join("VALIDATION.md"))?;
    let body = site.markdown(&report, Path::new(""), "validation/", 1);
    site.page("validation/report.html", "Validation report", &body)?;
    site.write_validation_index(&cases)?;
    for c in &cases {
        site.write_case_page(c, &report)?;
    }
    let user_cases = site.write_user_folders(&cases)?;
    site.write_quick_tests(&cases)?;
    site.copy_assets()?;
    println!("wrote documentation for {} cases ({} runnable from the package) and {} pictures to {}", cases.len(), user_cases, site.images.len(), out.display());
    Ok(true)
}

fn workspace_version() -> String {
    let s = fs::read_to_string(crate::root().join("Cargo.toml")).unwrap_or_default();
    let v: toml::Value = toml::from_str(&s).unwrap_or(toml::Value::Integer(0));
    v.get("workspace").and_then(|w| w.get("package")).and_then(|p| p.get("version")).and_then(|v| v.as_str()).unwrap_or("?").to_string()
}

fn read(p: &Path) -> Result<String, String> {
    fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))
}

fn mkdir(p: &Path) -> Result<(), String> {
    fs::create_dir_all(p).map_err(|e| format!("{}: {e}", p.display()))
}

fn write(p: &Path, s: &str) -> Result<(), String> {
    if let Some(d) = p.parent() {
        mkdir(d)?;
    }
    fs::write(p, s).map_err(|e| format!("{}: {e}", p.display()))
}

/// Windows batch files want CRLF line ends.
fn write_bat(p: &Path, s: &str) -> Result<(), String> {
    write(p, &s.replace('\n', "\r\n"))
}

pub fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// GitHub's heading anchors: lower case, punctuation dropped (except - and _), spaces to -.
pub fn slug(text: &str) -> String {
    text.trim()
        .to_lowercase()
        .chars()
        .filter_map(|c| match c {
            ' ' => Some('-'),
            c if c.is_alphanumeric() || c == '-' || c == '_' => Some(c),
            _ => None,
        })
        .collect()
}

/// Normalise `a/b/../c` to `a/c`; `None` if it climbs out of the repository.
fn normalise(p: &Path) -> Option<PathBuf> {
    let mut out: Vec<String> = Vec::new();
    for c in p.components() {
        match c {
            std::path::Component::ParentDir => {
                out.pop()?;
            }
            std::path::Component::Normal(s) => out.push(s.to_string_lossy().to_string()),
            _ => {}
        }
    }
    Some(out.iter().collect())
}

/// The markdown of one section of VALIDATION.md: from the heading whose anchor is `anchor` up to
/// the next heading of the same or a higher level.
pub fn section(md: &str, anchor: &str) -> Option<String> {
    let mut start = None;
    let mut level = 0;
    let mut out = Vec::new();
    let mut fence = false;
    let mut seen: HashMap<String, usize> = HashMap::new();
    for line in md.lines() {
        if line.trim_start().starts_with("```") {
            fence = !fence;
        }
        let hashes = if fence { 0 } else { line.chars().take_while(|c| *c == '#').count() };
        if hashes > 0 && line[hashes..].starts_with(' ') {
            let text: String = line[hashes..].chars().filter(|c| *c != '`' && *c != '*').collect();
            let mut id = slug(&text);
            let n = seen.entry(id.clone()).or_insert(0);
            if *n > 0 {
                id = format!("{id}-{n}");
            }
            *n += 1;
            if start.is_some() && hashes <= level {
                break;
            }
            if start.is_none() && id == anchor {
                start = Some(());
                level = hashes;
                continue;
            }
        }
        if start.is_some() {
            out.push(line);
        }
    }
    start.map(|_| out.join("\n"))
}

struct Site {
    root: PathBuf,
    out: PathBuf,
    /// repository-relative source → file name under documentation/images/
    images: BTreeMap<PathBuf, String>,
    version: String,
}

impl Site {
    /// Rewrite a link found in a markdown file in `src_dir` (repository-relative) for a page
    /// in `page_dir` ("" or "validation/") under documentation/.
    fn link(&mut self, url: &str, src_dir: &Path, page_dir: &str, image: bool) -> String {
        if url.starts_with('#') || url.contains("://") || url.starts_with("mailto:") {
            return url.to_string();
        }
        let (path, anchor) = match url.find('#') {
            Some(i) => (&url[..i], &url[i..]),
            None => (url, ""),
        };
        let Some(repo_path) = normalise(&src_dir.join(path)) else {
            return url.to_string();
        };
        let p = repo_path.to_string_lossy().replace('\\', "/");
        let p = p.trim_end_matches('/');
        let target = if p == "VALIDATION.md" {
            "validation/report.html".to_string()
        } else if let Some((_, page, _)) = PAGES.iter().find(|(src, ..)| *src == p) {
            page.to_string()
        } else if p == "validation/README.md" || p == "validation" {
            "validation/index.html".to_string()
        } else if let Some(id) = p
            .strip_prefix("validation/")
            .and_then(|r| r.strip_suffix("/mesh-study.csv"))
            .filter(|id| !id.contains('/') && self.root.join(&repo_path).is_file())
        {
            format!("validation/{id}-mesh-study.csv")
        } else if let Some(id) = p
            .strip_prefix("validation/")
            .map(|r| r.trim_end_matches("/README.md"))
            .filter(|id| !id.contains('/') && self.root.join("validation").join(id).join("case.toml").exists())
        {
            format!("validation/{id}.html")
        } else if image && self.root.join(&repo_path).is_file() {
            let name = p.replace('/', "_");
            self.images.insert(repo_path.clone(), name.clone());
            format!("images/{name}")
        } else {
            return format!("{REPO_URL}{p}{anchor}");
        };
        let rel = match page_dir {
            "" => target,
            d => match target.strip_prefix(d) {
                Some(t) => t.to_string(),
                None => format!("../{target}"),
            },
        };
        format!("{rel}{anchor}")
    }

    /// Markdown to HTML with GitHub-style heading anchors, links rewritten for the page, and
    /// headings shifted so the first level used becomes `<h{top}>`.
    fn markdown(&mut self, md: &str, src_dir: &Path, page_dir: &str, top: usize) -> String {
        let opts = Options::ENABLE_TABLES | Options::ENABLE_STRIKETHROUGH | Options::ENABLE_FOOTNOTES;
        // GitHub guides link back to the project. The HTML template has its own masthead.
        let md = match md.split_once('\n') {
            Some((first, rest)) if first.starts_with("<a href=") && first.contains(WORDMARK) => rest,
            _ => md,
        };
        let events: Vec<Event> = Parser::new_ext(md, opts).collect();
        let min_level = events
            .iter()
            .filter_map(|e| match e {
                Event::Start(Tag::Heading { level, .. }) => Some(*level as usize),
                _ => None,
            })
            .min()
            .unwrap_or(1);
        let shift = |l: HeadingLevel| -> HeadingLevel {
            let n = (l as usize + top).saturating_sub(min_level).clamp(1, 6);
            HeadingLevel::try_from(n).unwrap_or(HeadingLevel::H6)
        };
        let mut seen: HashMap<String, usize> = HashMap::new();
        let mut out: Vec<Event> = Vec::with_capacity(events.len());
        let mut i = 0;
        while i < events.len() {
            match &events[i] {
                Event::Start(Tag::Heading { level, classes, attrs, .. }) => {
                    let mut text = String::new();
                    for e in &events[i + 1..] {
                        match e {
                            Event::End(TagEnd::Heading(_)) => break,
                            Event::Text(t) | Event::Code(t) => text.push_str(t),
                            _ => {}
                        }
                    }
                    let mut id = slug(&text);
                    let n = seen.entry(id.clone()).or_insert(0);
                    if *n > 0 {
                        id = format!("{id}-{n}");
                    }
                    *n += 1;
                    out.push(Event::Start(Tag::Heading { level: shift(*level), id: Some(CowStr::from(id)), classes: classes.clone(), attrs: attrs.clone() }));
                }
                Event::End(TagEnd::Heading(level)) => out.push(Event::End(TagEnd::Heading(shift(*level)))),
                Event::Start(Tag::Link { link_type, dest_url, title, id }) => {
                    let d = self.link(dest_url, src_dir, page_dir, false);
                    out.push(Event::Start(Tag::Link { link_type: *link_type, dest_url: CowStr::from(d), title: title.clone(), id: id.clone() }));
                }
                Event::Start(Tag::Image { link_type, dest_url, title, id }) => {
                    let d = self.link(dest_url, src_dir, page_dir, true);
                    out.push(Event::Start(Tag::Image { link_type: *link_type, dest_url: CowStr::from(d), title: title.clone(), id: id.clone() }));
                }
                e => out.push(e.clone()),
            }
            i += 1;
        }
        let mut s = String::new();
        html::push_html(&mut s, out.into_iter());
        s
    }

    /// A page under documentation/ with the shared header and style.
    fn page(&self, rel: &str, title: &str, body: &str) -> Result<(), String> {
        let up = "../".repeat(rel.matches('/').count());
        let html = format!(
            "<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
             <title>{t} · FluidCraft {v}</title>\n<link rel=\"icon\" href=\"{up}{FAVICON}\" type=\"image/svg+xml\">\n<style>{CSS}</style>\n</head>\n<body>\n\
             <header class=\"masthead\"><nav aria-label=\"Documentation\">\
             <a class=\"brand\" href=\"{up}index.html\"><img src=\"{up}{WORDMARK}\" alt=\"FluidCraft\" width=\"180\" height=\"28\"> <span>{v}</span></a>\
             <div class=\"nav-links\"><a href=\"{up}user-guide.html\">User guide</a> \
             <a href=\"{up}ai-agents.html\">AI agents</a> <a href=\"{up}validation/index.html\">Validation</a> \
             <a href=\"{up}validation/report.html\">Validation report</a> <a href=\"{up}comparison.html\">Comparison</a></div></nav></header>\n\
             <main>\n{body}\n</main>\n<footer>Generated by <code>cargo xtask docs</code> from the FluidCraft repository. AGPL-3.0-or-later.</footer>\n</body>\n</html>\n",
            t = esc(title),
            v = esc(&self.version),
        );
        write(&self.out.join("documentation").join(rel), &html)
    }

    fn write_start_page(&self, cases: &[Case]) -> Result<(), String> {
        let user = cases.iter().filter(|c| !c.user.is_empty()).count();
        let body = format!(
            "<h1>FluidCraft {v}</h1>\n\
<p>FluidCraft is an open-source CFD program: a lattice Boltzmann solver for fast, GPU-driven
external flow and a finite-volume RANS solver, set up in FluidCraft Studio.</p>\n\
<h2 id=\"start\">Getting started</h2>\n<ol>\n\
<li>Double-click <code>fluidcraft-studio.exe</code>.</li>\n\
<li>File → New case… (Ctrl+N), pick a template and fill in the form, or File → Open case… and
pick <code>examples\\sphere\\sphere.fluidcraft.toml</code>. Press Run.</li>\n\
<li>The <a href=\"user-guide.html\">user guide</a> walks through the simulation tree, scenes,
plots and the command line.</li>\n\
<li>To let an AI agent (Claude, Codex, Cursor, …) set up and run cases for you, connect it to
<code>fluidcraft-mcp.exe</code>: see <a href=\"ai-agents.html\">AI agents</a>.</li>\n</ol>\n\
<h2 id=\"layout\">What is in the package</h2>\n<table>\n<thead><tr><th>Folder or file</th><th>What it holds</th></tr></thead>\n<tbody>\n\
<tr><td><code>fluidcraft-studio.exe</code></td><td>The desktop app</td></tr>\n\
<tr><td><code>fluidcraft.exe</code></td><td>Command line: run cases, validation, wind tunnel (run fluidcraft.exe --help for help)</td></tr>\n\
<tr><td><code>fluidcraft-mcp.exe</code></td><td>Lets an AI agent set up and run cases (see <a href=\"ai-agents.html\">AI agents</a>)</td></tr>\n\
<tr><td><code>README.txt</code>, <code>WHATS_NEW.txt</code></td><td>Quick start, and what is new in this version</td></tr>\n\
<tr><td><code>examples\\</code></td><td>Example cases to open in Studio or run with a double-click</td></tr>\n\
<tr><td><code>validation\\</code></td><td><b>Validation you run yourself</b>: {user} benchmark cases, one folder each, compared against
published data. Each folder has a page here under <a href=\"validation/index.html\">Validation</a>.</td></tr>\n\
<tr><td><code>tests\\</code></td><td><b>Automatic tests</b>: a quick pass/fail check of this installation and a GPU benchmark</td></tr>\n\
<tr><td><code>documentation\\</code></td><td>These pages</td></tr>\n</tbody>\n</table>\n\
<h2 id=\"validation\">How do I know the results are right?</h2>\n\
<p>The solvers are checked against published benchmarks. The <a href=\"validation/index.html\">validation pages</a>
list {n} cases with their reference data, sources, set-up, results against the reference and
how to run them. Cases marked <i>partial</i> or <i>not validated</i> say what does not match yet.</p>\n",
            v = esc(&self.version),
            n = cases.len(),
        );
        self.page("index.html", "Start", &body)
    }

    fn write_validation_index(&self, cases: &[Case]) -> Result<(), String> {
        let mut b = String::from(
            "<h1>Validation</h1>\n\
<p>Explore how FluidCraft compares with exact solutions and published reference data in the
<a href=\"report.html#benchmark-stories\">benchmark stories</a> or browse the full catalogue below.</p>\n\
<p>Run the source suite with <code>cargo xtask validate</code>. The quick tier includes smoke and
regression tests. Individual case pages specify which runs reproduce published results and which
cases also ship with Windows batch files under <code>validation\\</code>.</p>\n\
<h2 id=\"status\">Status</h2>\n<table>\n<tbody>\n\
<tr><td><span class=\"st verified\">verified</span></td><td>Meets an exact, analytical or manufactured solution within its tolerances</td></tr>\n\
<tr><td><span class=\"st validated\">validated</span></td><td>Meets a published experiment or benchmark within its tolerances</td></tr>\n\
<tr><td><span class=\"st partial\">partial</span></td><td>The case page documents which metrics or parts of the benchmark meet the reference and which still have gaps</td></tr>\n\
<tr><td><span class=\"st not-validated\">not validated</span></td><td>Validation against the reference is pending or the measured results miss the target</td></tr>\n\
</tbody>\n</table>\n\
<h2 id=\"cases\">Cases</h2>\n",
        );
        b.push_str(CASE_FILTERS);
        let _ = writeln!(b, "<p id=\"case-count\" role=\"status\">{} cases</p>", cases.len());
        b.push_str(
            "<div class=\"case-table\" role=\"region\" aria-label=\"Validation cases\" tabindex=\"0\">\n\
<table id=\"case-results\">\n<thead><tr><th scope=\"col\">Case</th><th scope=\"col\">Solver</th><th scope=\"col\">What it tests</th><th scope=\"col\">Status</th><th scope=\"col\">Run from</th></tr></thead>\n<tbody>\n",
        );
        for c in cases {
            let (availability, pkg) = if c.user.is_empty() {
                ("source", "Source".to_string())
            } else {
                ("packaged", format!("Source or Windows package<br><code>validation\\{}</code>", esc(&c.id)))
            };
            let _ = writeln!(
                b,
                "<tr data-status=\"{status}\" data-availability=\"{availability}\"><td><a href=\"{id}.html\">{t}</a><br><small><code>{id}</code></small></td><td>{s}</td><td>{tests}</td><td>{st}</td><td>{pkg}</td></tr>",
                id = esc(&c.id),
                t = esc(&c.title),
                s = esc(&c.solver),
                tests = esc(&c.tests),
                st = badge(c.status),
                status = c.status.label(),
            );
        }
        b.push_str("</tbody>\n</table>\n</div>\n");
        b.push_str(CASE_FILTER_SCRIPT);
        self.page("validation/index.html", "Validation", &b)
    }

    fn write_case_page(&mut self, c: &Case, report: &str) -> Result<(), String> {
        let mut b = String::new();
        let _ = writeln!(b, "<h1>{}</h1>", esc(&c.title));
        let _ = writeln!(
            b,
            "<p class=\"meta\">{st} · solver <b>{s}</b> · case <code>{id}</code>{wp}</p>",
            st = badge(c.status),
            s = esc(&c.solver),
            id = esc(&c.id),
            wp = if c.work_package.is_empty() { String::new() } else { format!(" · {}", esc(&c.work_package)) }
        );
        let _ = writeln!(b, "<h2 id=\"tests\">What it tests</h2>\n<p>{}</p>", esc(&c.tests));

        // Keep the recorded mesh study available alongside the case even in offline builds.
        let study = c.dir.join("mesh-study.csv");
        if study.is_file() {
            let dest = self.out.join("documentation/validation").join(format!("{}-mesh-study.csv", c.id));
            fs::copy(&study, dest).map_err(|e| format!("{}: {e}", study.display()))?;
        }

        // reference data: reference.csv as it is (its columns differ between solvers)
        let (notes, header, rows) = csv_table(&read(&c.dir.join("reference.csv"))?);
        b.push_str("<h2 id=\"reference\">Reference data and source</h2>\n");
        if rows.is_empty() {
            b.push_str("<p>No tabulated reference values; the notes and the write-up below say what the case is compared with.</p>\n");
        } else {
            b.push_str("<table>\n<thead><tr>");
            for h in &header {
                let _ = write!(b, "<th>{}</th>", esc(h));
            }
            b.push_str("</tr></thead>\n<tbody>\n");
            for r in &rows {
                b.push_str("<tr>");
                for v in r {
                    let _ = write!(b, "<td>{}</td>", esc(&short_number(v)));
                }
                b.push_str("</tr>\n");
            }
            b.push_str("</tbody>\n</table>\n");
        }
        if !notes.is_empty() {
            b.push_str("<ul class=\"notes\">\n");
            for n in notes {
                let _ = writeln!(b, "<li>{}</li>", esc(&n));
            }
            b.push_str("</ul>\n");
        }

        // set-up and results: the case README, then its section of VALIDATION.md
        let readme = read(&c.dir.join("README.md"))?;
        let readme = strip_title(&readme);
        let src_dir = PathBuf::from("validation").join(&c.id);
        b.push_str("<h2 id=\"write-up\">Set-up and results</h2>\n");
        b.push_str(&self.markdown(&readme, &src_dir, "validation/", 3));
        if let Some(anchor) = c.doc.strip_prefix("VALIDATION.md#") {
            if let Some(sec) = section(report, anchor) {
                let _ = writeln!(
                    b,
                    "<h2 id=\"report\">From the validation report</h2>\n<p class=\"meta\">Section <a href=\"report.html#{a}\">{a}</a> of the validation report.</p>",
                    a = esc(anchor)
                );
                b.push_str(&self.markdown(&sec, Path::new(""), "validation/", 3));
            }
        }

        // acceptance criteria
        let tol = c.tolerances()?;
        if !(tol.checks.is_empty() && tol.parity.is_empty() && tol.order.is_empty()) {
            b.push_str("<h2 id=\"criteria\">Acceptance criteria (automatic tests)</h2>\n<table>\n<thead><tr><th>Metric</th><th>Run</th><th>Criterion</th><th>Why</th></tr></thead>\n<tbody>\n");
            for k in &tol.checks {
                let mut crit = Vec::new();
                if let Some(e) = k.max_abs_error_pct {
                    crit.push(format!("|error| ≤ {} %", num(e)));
                }
                if let Some(m) = k.max_abs {
                    crit.push(format!("|value| ≤ {}", num(m)));
                }
                if let Some(m) = k.min {
                    crit.push(format!("≥ {}", num(m)));
                }
                if let Some(m) = k.max {
                    crit.push(format!("≤ {}", num(m)));
                }
                if k.in_reference_band {
                    crit.push("inside the reference band".into());
                }
                if k.informational {
                    crit.push("reported only (known gap)".into());
                }
                let run = [k.grid.clone(), k.case.clone()].into_iter().flatten().collect::<Vec<_>>().join(", ");
                let _ = writeln!(
                    b,
                    "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                    esc(&k.metric),
                    esc(if run.is_empty() { "all" } else { &run }),
                    esc(&crit.join(", ")),
                    esc(&k.note)
                );
            }
            for p in &tol.parity {
                let _ = writeln!(
                    b,
                    "<tr><td>{}</td><td>{} vs {}</td><td>relative difference ≤ {}{}</td><td>{}</td></tr>",
                    esc(&p.metric),
                    esc(&p.grids[0]),
                    esc(&p.grids[1]),
                    num(p.max_rel_diff),
                    if p.informational { ", reported only" } else { "" },
                    esc(&p.note)
                );
            }
            for o in &tol.order {
                let _ = writeln!(
                    b,
                    "<tr><td>{}</td><td>{}</td><td>observed order ≥ {}{}</td><td>{}</td></tr>",
                    esc(&o.metric),
                    esc(&o.grids.join(" → ")),
                    num(o.min_order),
                    if o.informational { ", reported only" } else { "" },
                    esc(&o.note)
                );
            }
            b.push_str("</tbody>\n</table>\n");
        }

        // how to run
        b.push_str("<h2 id=\"run\">How to run it</h2>\n");
        if c.user.is_empty() {
            b.push_str(
                "<p>This case is not in the Windows package yet: the shipped <code>fluidcraft.exe</code> cannot run it on its own. It runs from the source code (below).</p>\n",
            );
        } else {
            let _ = writeln!(b, "<p>In the Windows package, open the folder <code>validation\\{}</code> and double-click:</p>\n<ul>", esc(&c.id));
            for u in &c.user {
                let time = u.minutes.map(|m| format!(" (about {} min)", num(m))).unwrap_or_default();
                let expect = if u.expect.is_empty() { String::new() } else { format!("<br>Expect: {}", esc(&u.expect)) };
                let _ = writeln!(b, "<li><code>{}.bat</code>{time}: runs <code>fluidcraft.exe {}</code>{expect}</li>", esc(&u.label), esc(&u.args.join(" ")));
            }
            b.push_str("</ul>\n<p>The printed lines give each metric with the reference, the error in percent and whether it is inside the reference band. Results and pictures are written to that folder.</p>\n");
        }
        let _ = writeln!(b, "<p>From the source code, every run with its acceptance criteria:</p>\n<pre><code>cargo xtask validate {id}                 # quick runs\ncargo xtask validate {id} --tier full     # every run{gpu}</code></pre>", id = esc(&c.id), gpu = if c.runs.iter().any(|r| r.gpu) { format!("\ncargo xtask validate {} --gpu           # include GPU runs", esc(&c.id)) } else { String::new() });
        b.push_str("<table>\n<thead><tr><th>Run</th><th>Tier</th><th>Command</th></tr></thead>\n<tbody>\n");
        for r in &c.runs {
            let cmd = match c.runner {
                RunnerKind::Fluidcraft => format!("fluidcraft {}", r.args.join(" ")),
                RunnerKind::CargoTest => format!(
                    "cargo test --release -p {} --test {}{}",
                    r.package.as_deref().unwrap_or("?"),
                    r.test.as_deref().unwrap_or("?"),
                    r.filter.as_deref().map(|f| format!(" {f}")).unwrap_or_default()
                ),
            };
            let _ = writeln!(b, "<tr><td>{}</td><td>{}{}</td><td><code>{}</code></td></tr>", esc(&r.grid), r.tier.name(), if r.gpu { ", GPU" } else { "" }, esc(&cmd));
        }
        b.push_str("</tbody>\n</table>\n");
        let _ = writeln!(
            b,
            "<p class=\"meta\">Case files: <a href=\"{REPO_URL}validation/{id}\">validation/{id}/</a> (case.toml, reference.csv, tolerances.toml, README.md).</p>",
            id = esc(&c.id)
        );
        self.page(&format!("validation/{}.html", c.id), &c.title, &b)
    }

    /// `validation/<id>/` for each case with `[[user]]` runs.
    fn write_user_folders(&self, cases: &[Case]) -> Result<usize, String> {
        let mut n = 0;
        for c in cases.iter().filter(|c| !c.user.is_empty()) {
            n += 1;
            let dir = self.out.join("validation").join(&c.id);
            mkdir(&dir)?;
            for u in &c.user {
                let bat = format!(
                    "@echo off\nrem {title}\nrem Generated by `cargo xtask docs` from validation/{id}/case.toml; edit that file, not this one.\ncd /d \"%~dp0\"\necho {title}\n{expect}echo.\n\"..\\..\\fluidcraft.exe\" {args}\necho.\necho Compare with the reference: open Documentation.html in this folder\npause\n",
                    title = bat_text(&c.title),
                    id = c.id,
                    expect = if u.expect.is_empty() { String::new() } else { format!("echo Expect: {}\n", bat_text(&u.expect)) },
                    args = u.args.join(" "),
                );
                write_bat(&dir.join(format!("{}.bat", u.label)), &bat)?;
            }
            let mut t = format!("{}\n{}\n\nWhat it tests: {}\nStatus: {}\n\n", c.title, "=".repeat(c.title.chars().count()), c.tests, c.status.label());
            let (notes, header, rows) = csv_table(&read(&c.dir.join("reference.csv"))?);
            if !rows.is_empty() || !notes.is_empty() {
                t.push_str("Reference:\n");
                for n in &notes {
                    let _ = writeln!(t, "  {n}");
                }
                for r in &rows {
                    let cells: Vec<String> = header.iter().zip(r).filter(|(_, v)| !v.is_empty()).map(|(h, v)| format!("{h}: {v}")).collect();
                    let _ = writeln!(t, "  - {}", cells.join("; "));
                }
                t.push('\n');
            }
            t.push_str("Run it: double-click\n");
            for u in &c.user {
                let _ = writeln!(
                    t,
                    "  {}.bat{}{}",
                    u.label,
                    u.minutes.map(|m| format!("  (about {} min)", num(m))).unwrap_or_default(),
                    if u.expect.is_empty() { String::new() } else { format!("\n    expect: {}", u.expect) }
                );
            }
            t.push_str("\nSet-up, results against the reference and sources: open Documentation.html in this folder.\n");
            write(&dir.join("README.txt"), &t.replace('\n', "\r\n"))?;
            let docs = "../../documentation/";
            let page = format!("{docs}validation/{}.html", c.id);
            write(
                &dir.join("Documentation.html"),
                &format!(
                    "<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n\
                     <meta http-equiv=\"refresh\" content=\"0; url={page}\">\n<title>{t} · FluidCraft</title>\n\
                     <link rel=\"icon\" href=\"{docs}{FAVICON}\" type=\"image/svg+xml\">\n<style>{CSS}</style>\n</head>\n<body>\n\
                     <header class=\"masthead\"><nav aria-label=\"Documentation\"><a class=\"brand\" href=\"{docs}index.html\">\
                     <img src=\"{docs}{WORDMARK}\" alt=\"FluidCraft\" width=\"180\" height=\"28\"></a></nav></header>\n\
                     <main><h1>{t}</h1><a href=\"{page}\">Open case documentation</a></main>\n</body>\n</html>\n",
                    t = esc(&c.title)
                ),
            )?;
        }
        Ok(n)
    }

    /// `tests/Quick test (CPU).bat` and `tests/Quick test (GPU).bat`: the quick-tier runs of
    /// the suite that fluidcraft.exe can do. A run fails when it exits with an error or a metric misses its
    /// limit in tolerances.toml for that grid (`--max-error`; the published band is for the finest grids).
    fn write_quick_tests(&self, cases: &[Case]) -> Result<(), String> {
        for gpu in [false, true] {
            let runs: Vec<(&Case, &case::Run)> = cases
                .iter()
                .filter(|c| c.runner == RunnerKind::Fluidcraft && c.status != Status::NotValidated)
                .flat_map(|c| c.runs.iter().filter(|r| r.tier == Tier::Quick && (gpu || !r.gpu)).map(move |r| (c, r)))
                .collect();
            // the same command in two cases (e.g. the CPU half of a parity check) runs once
            // the harness adds --gpu to a GPU run's arguments; do the same here
            let gpu_args = |r: &case::Run| {
                let mut a = r.args.clone();
                if r.gpu && !a.iter().any(|x| x == "--gpu") {
                    a.push("--gpu".into());
                }
                a
            };
            let mut seen = std::collections::HashSet::new();
            let runs: Vec<_> = runs.into_iter().filter(|(_, r)| seen.insert(gpu_args(r))).collect();
            let mut s = format!(
                "@echo off\nsetlocal EnableExtensions\nrem Quick automatic test of this installation: the quick-tier runs of the validation suite\nrem that fluidcraft.exe can do{}. Generated by `cargo xtask docs`; do not edit.\nrem Pass --no-pause for an unattended check; exit status is 0 on success, 1 on failure.\ncd /d \"%~dp0\"\nset LOG=quick-test.log\nset FAILED=0\necho FluidCraft quick test > %LOG%\n",
                if gpu { ", including the GPU runs" } else { "" }
            );
            for (i, (c, r)) in runs.iter().enumerate() {
                // the suite's own limits for this grid (tolerances.toml), not the published band,
                // which only the finest grids are meant to reach
                let tol = c.tolerances()?;
                let mut args = gpu_args(r).join(" ");
                for k in tol.checks.iter().filter(|k| !k.informational && k.case.is_none() && k.when.is_empty() && k.grid.as_ref().is_none_or(|g| g == &r.grid)) {
                    if let Some(pct) = k.max_abs_error_pct {
                        args.push_str(&format!(" --max-error {}={}", k.metric, pct));
                    }
                }
                let _ = write!(
                    s,
                    "echo [{k}/{n}] {id} {grid}\necho. >> %LOG%\necho == {id} {grid} >> %LOG%\n\"..\\fluidcraft.exe\" {args} >> %LOG% 2>&1 || (\n  echo     FAILED: a metric missed its limit, or the run stopped with an error. See the log.\n  set FAILED=1\n)\n",
                    k = i + 1,
                    n = runs.len(),
                    id = c.id,
                    grid = r.grid,
                    args = args
                );
            }
            s.push_str("echo.\nif %FAILED%==0 (\n  echo ALL PASSED. Log: tests\\%LOG%\n) else (\n  echo SOME TESTS FAILED. Log: tests\\%LOG%\n)\nif /i not \"%~1\"==\"--no-pause\" pause\nendlocal & exit /b %FAILED%\n");
            let name = if gpu { "Quick test (GPU).bat" } else { "Quick test (CPU).bat" };
            write_bat(&self.out.join("tests").join(name), &s)?;
        }
        Ok(())
    }

    fn copy_assets(&self) -> Result<(), String> {
        let docs = self.out.join("documentation");
        mkdir(&docs.join("assets"))?;
        for asset in [FAVICON, WORDMARK] {
            fs::copy(self.root.join("site").join(asset), docs.join(asset)).map_err(|e| format!("{asset}: {e}"))?;
        }
        let dir = docs.join("images");
        mkdir(&dir)?;
        for (src, name) in &self.images {
            fs::copy(self.root.join(src), dir.join(name)).map_err(|e| format!("{}: {e}", src.display()))?;
        }
        Ok(())
    }
}

/// A CSV file as (comment lines, header, rows). Fields may be quoted; `#` lines are notes.
pub fn csv_table(s: &str) -> (Vec<String>, Vec<String>, Vec<Vec<String>>) {
    let mut notes = Vec::new();
    let mut header = Vec::new();
    let mut rows = Vec::new();
    for line in s.lines() {
        let l = line.trim();
        if l.is_empty() {
            continue;
        }
        if let Some(n) = l.strip_prefix('#') {
            if !n.trim().is_empty() {
                notes.push(n.trim().to_string());
            }
            continue;
        }
        let mut cells = Vec::new();
        let mut cur = String::new();
        let mut quoted = false;
        let mut chars = l.chars().peekable();
        while let Some(ch) = chars.next() {
            match ch {
                '"' if quoted && chars.peek() == Some(&'"') => {
                    cur.push('"');
                    chars.next();
                }
                '"' => quoted = !quoted,
                ',' if !quoted => cells.push(std::mem::take(&mut cur).trim().to_string()),
                c => cur.push(c),
            }
        }
        cells.push(cur.trim().to_string());
        if header.is_empty() {
            header = cells;
        } else {
            rows.push(cells);
        }
    }
    (notes, header, rows)
}

/// Drop the first `# heading` line: the page already has the title.
fn strip_title(md: &str) -> String {
    let mut lines = md.lines().peekable();
    while lines.peek().is_some_and(|l| l.trim().is_empty()) {
        lines.next();
    }
    if lines.peek().is_some_and(|l| l.starts_with("# ")) {
        lines.next();
    }
    lines.collect::<Vec<_>>().join("\n")
}

/// Text safe for `echo` in a batch file: ASCII, no shell metacharacters, `%` doubled.
fn bat_text(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        match c {
            'ω' => out.push('w'),
            'ε' => out.push('e'),
            '–' | '—' => out.push('-'),
            '±' => out.push_str("+-"),
            '%' => out.push_str("%%"),
            '&' | '|' | '<' | '>' | '^' => out.push(' '),
            c if c.is_ascii() => out.push(c),
            _ => out.push('?'),
        }
    }
    out
}

/// A long number from a CSV cell to 6 significant digits; anything else unchanged.
fn short_number(v: &str) -> String {
    match v.parse::<f64>() {
        Ok(x) if v.len() > 9 && x.is_finite() && x != 0.0 => {
            let digits = (5 - x.abs().log10().floor() as i32).max(0) as usize;
            if x.abs() < 1e-3 || x.abs() >= 1e6 {
                format!("{x:.5e}")
            } else {
                let s = format!("{x:.digits$}");
                if s.contains('.') {
                    s.trim_end_matches('0').trim_end_matches('.').to_string()
                } else {
                    s
                }
            }
        }
        _ => v.to_string(),
    }
}

fn num(x: f64) -> String {
    if x != 0.0 && (x.abs() < 1e-3 || x.abs() >= 1e6) {
        format!("{x:e}")
    } else {
        let s = format!("{x:.6}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn badge(s: Status) -> String {
    let class = match s {
        Status::Validated => "validated",
        Status::Verified => "verified",
        Status::Partial => "partial",
        Status::NotValidated => "not-validated",
    };
    format!("<span class=\"st {class}\">{}</span>", s.label())
}

const CASE_FILTERS: &str = r#"
<form id="case-filters" role="search" aria-label="Filter validation cases" hidden>
  <div class="case-filters">
    <label>Search cases <input name="query" type="search" placeholder="Title, ID, solver or topic"></label>
    <label>Status <select name="status">
      <option value="">Any status</option>
      <option value="verified">Verified</option>
      <option value="validated">Validated</option>
      <option value="partial">Partial</option>
      <option value="not validated">Not validated</option>
    </select></label>
    <label>Availability <select name="availability">
      <option value="">Any availability</option>
      <option value="packaged">Windows package</option>
      <option value="source">Source only</option>
    </select></label>
    <button type="reset">Reset filters</button>
  </div>
</form>
"#;

const CASE_FILTER_SCRIPT: &str = r#"
<script>
(() => {
  const form = document.getElementById('case-filters');
  const { query, status, availability } = form.elements;
  const count = document.getElementById('case-count');
  const rows = [...document.querySelectorAll('#case-results tbody tr')].map(row => ({
    row,
    text: [...row.cells].slice(0, 3).map(cell => cell.textContent).join(' ').toLowerCase(),
  }));
  const params = new URLSearchParams(location.search);
  const controls = [query, status, availability];
  for (const control of controls) {
    const preset = params.get(control.name);
    if (preset && (control === query || [...control.options].some(option => option.value === preset))) {
      control.value = preset;
    }
  }

  function filter() {
    const terms = query.value.toLowerCase().trim().split(/\s+/);
    let shown = 0;
    for (const { row, text } of rows) {
      const matches = terms.every(term => text.includes(term))
        && (!status.value || row.dataset.status === status.value)
        && (!availability.value || row.dataset.availability === availability.value);
      row.hidden = !matches;
      if (matches) shown++;
    }
    const summary = `${shown} of ${rows.length} cases`;
    if (count.textContent !== summary) count.textContent = summary;
    if (location.protocol === 'https:' || location.protocol === 'http:') {
      const url = new URL(location.href);
      for (const control of controls) {
        if (control.value) url.searchParams.set(control.name, control.value);
        else url.searchParams.delete(control.name);
      }
      if (url.href !== location.href) history.replaceState(null, '', url);
    }
  }

  form.addEventListener('input', filter);
  form.addEventListener('submit', event => {
    event.preventDefault();
    filter();
  });
  form.addEventListener('reset', () => setTimeout(filter, 0));
  form.hidden = false;
  filter();
})();
</script>
"#;

const CSS: &str = "
:root{color-scheme:light dark;--bg:#fff;--fg:#1b1f24;--muted:#5b6570;--line:#d8dee4;--code:#f3f5f7;--link:#0b62c4;
--ok:#1a7f37;--okbg:#dafbe1;--warn:#9a6700;--warnbg:#fff8c5;--bad:#cf222e;--badbg:#ffebe9;--ver:#0550ae;--verbg:#ddf4ff}
@media (prefers-color-scheme:dark){:root{--bg:#0f1318;--fg:#e6edf3;--muted:#9aa5b1;--line:#30363d;--code:#161b22;--link:#58a6ff;
--ok:#3fb950;--okbg:#12261b;--warn:#d29922;--warnbg:#2a2210;--bad:#f85149;--badbg:#2d1214;--ver:#79c0ff;--verbg:#0c2138}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.55 system-ui,-apple-system,'Segoe UI',sans-serif}
.masthead{border-bottom:1px solid var(--line);background:var(--bg)}
.masthead nav{display:flex;align-items:center;flex-wrap:wrap;gap:12px 32px;max-width:980px;margin:0 auto;padding:14px 16px}
.brand{display:inline-flex;align-items:center;gap:10px;flex-wrap:wrap}
.brand img{display:block;width:180px;border-radius:0}
.brand span{color:var(--muted);font-size:13px}
.nav-links{display:flex;flex-wrap:wrap;gap:4px 18px;font-size:14px}
@media (min-width:840px){.masthead{position:sticky;top:0;z-index:1}:target{scroll-margin-top:72px}}
main{max-width:980px;margin:0 auto;padding:16px 16px 48px}
footer{max-width:980px;margin:0 auto;padding:16px;color:var(--muted);font-size:13px;border-top:1px solid var(--line)}
a{color:var(--link);text-decoration:none}a:hover{text-decoration:underline}
h1{font-size:30px;line-height:1.2;margin:24px 0 8px}h2{font-size:22px;margin:32px 0 8px;padding-bottom:4px;border-bottom:1px solid var(--line)}
h3{font-size:18px;margin:24px 0 6px}h4,h5,h6{font-size:16px;margin:18px 0 4px}
main :not(pre)>code{overflow-wrap:anywhere}
code{background:var(--code);padding:1px 4px;border-radius:4px;font-size:90%}
pre{background:var(--code);padding:10px 12px;border-radius:6px;overflow-x:auto}pre code{padding:0;background:none}
table{border-collapse:collapse;margin:10px 0;display:block;overflow-x:auto;max-width:100%}
th,td{border:1px solid var(--line);padding:5px 9px;text-align:left;vertical-align:top}th{background:var(--code)}
img{max-width:100%;height:auto;border-radius:4px}
.meta{color:var(--muted)}.notes{color:var(--muted);font-size:14px}
.st{display:inline-block;padding:1px 8px;border-radius:10px;font-size:13px;font-weight:600;white-space:nowrap}
.validated{color:var(--ok);background:var(--okbg)}.verified{color:var(--ver);background:var(--verbg)}
.partial{color:var(--warn);background:var(--warnbg)}.not-validated{color:var(--bad);background:var(--badbg)}
.case-filters{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(10rem,100%),1fr));align-items:end;gap:12px}
.case-filters input,.case-filters select,.case-filters button{display:block;width:100%;min-height:44px;padding:6px 8px;border:1px solid var(--muted);border-radius:4px;background:var(--bg);color:var(--fg);font:inherit}
.case-filters button{cursor:pointer}
.case-table{overflow-x:auto}.case-table table{display:table;min-width:42rem}
@media (max-width:720px){
  .case-table table,.case-table tbody{display:block;min-width:0}
  .case-table thead{position:absolute;clip-path:inset(50%);height:1px;width:1px;overflow:hidden}
  .case-table tr:not([hidden]){display:grid;grid-template-columns:auto 1fr;align-items:baseline;gap:6px 12px;padding:16px 0;border-top:1px solid var(--line)}
  .case-table td{grid-column:1/-1;padding:0;border:0;overflow-wrap:anywhere}
  .case-table td:nth-child(2){grid-column:1;grid-row:2;font-size:14px;color:var(--muted)}
  .case-table td:nth-child(4){grid-column:2;grid-row:2}
  .case-table td:last-child{font-size:14px;color:var(--muted)}
}
";

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generated_guides_use_only_the_shared_masthead() {
        let mut site = Site { root: crate::root(), out: PathBuf::new(), images: BTreeMap::new(), version: "test".into() };
        for (src, _, _) in PAGES {
            let md = read(&site.root.join(src)).unwrap();
            let body = site.markdown(&md, Path::new("docs"), "", 1);
            assert!(body.starts_with("<h1"), "{src}");
            assert!(!body.contains(WORDMARK), "{src}");
        }
    }

    #[test]
    fn github_slugs() {
        assert_eq!(slug("4. Sphere, Re = 100"), "4-sphere-re--100");
        assert_eq!(slug("k-ω SST: backward-facing step (Driver & Seegmiller)"), "k-ω-sst-backward-facing-step-driver--seegmiller");
        assert_eq!(slug("Spalart–Allmaras: zero-pressure-gradient flat plate"), "spalartallmaras-zero-pressure-gradient-flat-plate");
    }

    #[test]
    fn section_stops_at_same_level() {
        let md = "# A\n\n## One\nx\n### Sub\ny\n## Two\nz\n";
        assert_eq!(section(md, "one").unwrap(), "x\n### Sub\ny");
        assert!(section(md, "three").is_none());
    }

    #[test]
    fn short_numbers() {
        assert_eq!(short_number("1.0917310910948732"), "1.09173");
        assert_eq!(short_number("2.717360621e-3"), "0.00271736");
        assert_eq!(short_number("5.57"), "5.57");
        assert_eq!(short_number("as sphere_analytic"), "as sphere_analytic");
    }

    #[test]
    fn csv_with_quotes_and_notes() {
        let (n, h, r) = csv_table("# note\na,b\n1,\"x, \"\"y\"\"\"\n");
        assert_eq!(n, vec!["note"]);
        assert_eq!(h, vec!["a", "b"]);
        assert_eq!(r, vec![vec!["1".to_string(), "x, \"y\"".to_string()]]);
    }

    #[test]
    fn every_doc_anchor_resolves() {
        let report = fs::read_to_string(crate::root().join("VALIDATION.md")).unwrap();
        assert!(section(&report, "benchmark-stories").is_some());
        for c in case::load_all().unwrap() {
            if let Some(a) = c.doc.strip_prefix("VALIDATION.md#") {
                assert!(section(&report, a).is_some(), "{}: VALIDATION.md has no section #{a}", c.id);
            }
        }
    }

    #[test]
    fn published_cylinder_mesh_study_matches_the_reference_data() {
        let mut site = Site { root: crate::root(), out: PathBuf::new(), images: BTreeMap::new(), version: "test".into() };
        let dir = Path::new("validation/fv-cylinder-2d1");
        assert_eq!(site.link("mesh-study.csv", dir, "validation/", false), "fv-cylinder-2d1-mesh-study.csv");
        let (_, _, references) = csv_table(&read(&site.root.join(dir).join("reference.csv")).unwrap());
        let (_, header, rows) = csv_table(&read(&site.root.join(dir).join("mesh-study.csv")).unwrap());
        let column = |name: &str| header.iter().position(|h| h == name).unwrap();
        assert_eq!(rows.len(), 3);
        for (row, faces) in rows.iter().zip(["60", "122", "248"]) {
            assert_eq!(row[column("cylinder_faces")], faces);
            for name in ["C_D", "C_L", "delta_p"] {
                let reference = references.iter().find(|r| r[1] == name).unwrap()[2].parse::<f64>().unwrap();
                let value = row[column(name)].parse::<f64>().unwrap();
                let error = row[column(&format!("{name}_error_pct"))].parse::<f64>().unwrap();
                // Coefficients have ten decimal places, signed percentages six.
                assert!((100.0 * (value / reference - 1.0) - error).abs() < 0.000002, "{faces} faces, {name}");
            }
        }
    }

    /// Execute the generated batch files with a tiny solver stand-in. A failed run must not
    /// be hidden by a later successful run (or by the final summary/pause commands).
    #[cfg(windows)]
    #[test]
    fn quick_tests_return_the_aggregate_status() {
        use std::os::windows::process::CommandExt;
        use std::process::{Command, Stdio};
        let out = crate::root().join("target").join(format!("quick batch tests {}", std::process::id()));
        let site = Site { root: crate::root(), out: out.clone(), images: BTreeMap::new(), version: "test".into() };
        let mut c = case::load_all().unwrap().into_iter().find(|c| c.id == "lbm-poiseuille").unwrap();
        let template = c.runs.iter().find(|r| r.tier == Tier::Quick && !r.gpu).unwrap().clone();
        for (args, missing, expected) in
            [(["pass", "pass-after"], false, 0), (["fail", "pass-after"], false, 1), (["crash", "pass-after"], false, 1), (["pass", "pass-after"], true, 1)]
        {
            c.runs = args
                .iter()
                .map(|arg| {
                    let mut r = template.clone();
                    r.args = vec![arg.to_string()];
                    r
                })
                .collect();
            site.write_quick_tests(&[c.clone()]).unwrap();
            write_bat(
                &out.join("solver.cmd"),
                "@echo off\necho %~1\nif \"%~1\"==\"fail\" exit /b 1\nrem A Win32 access violation has a signed-negative exit code.\nif \"%~1\"==\"crash\" exit /b -1073741819\nexit /b 0\n",
            )
            .unwrap();
            for device in ["CPU", "GPU"] {
                let name = format!("Quick test ({device}).bat");
                let path = out.join("tests").join(&name);
                let generated = fs::read_to_string(&path).unwrap();
                assert!(generated.is_ascii());
                assert!(!generated.replace("\r\n", "").contains('\n'), "batch files must use CRLF");
                if !missing {
                    fs::write(&path, generated.replace("\"..\\fluidcraft.exe\"", "call \"..\\solver.cmd\"")).unwrap();
                }
                // by path, not by bare name: cmd does not search the current folder where NoDefaultCurrentDirectoryInExePath is set
                let call = format!("call \".\\{name}\" --no-pause");
                let result = Command::new("cmd.exe").args(["/d", "/c"]).raw_arg(call).current_dir(out.join("tests")).stdin(Stdio::null()).output().unwrap();
                let stdout = String::from_utf8_lossy(&result.stdout);
                assert_eq!(result.status.code(), Some(expected), "{device}, missing={missing}: {stdout}\n{}", String::from_utf8_lossy(&result.stderr));
                assert!(stdout.contains(if expected == 0 { "ALL PASSED." } else { "SOME TESTS FAILED." }), "{stdout}");
                assert!(!stdout.contains("Press any key"), "--no-pause must skip the interactive prompt");
                if !missing {
                    let log = fs::read_to_string(out.join("tests/quick-test.log")).unwrap();
                    assert!(log.contains("pass-after"), "the run after a failure must still execute: {log}");
                }
            }
        }
        fs::remove_dir_all(out).unwrap();
    }
}
