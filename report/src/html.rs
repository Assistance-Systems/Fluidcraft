// SPDX-License-Identifier: AGPL-3.0-or-later
//! One self-contained HTML file per report: no scripts, no external files. Plots are inline
//! SVG, scenes are embedded PNG. Light and dark follow the reader's system; printing (or
//! "Save as PDF") gives clean pages.

use crate::model::*;
use crate::text::{self, t};
use base64::Engine;

fn icon_data_url() -> String {
    let icon = base64::engine::general_purpose::STANDARD.encode(include_bytes!("../../site/assets/app-16.svg"));
    format!("data:image/svg+xml;base64,{icon}")
}

/// Escape text for HTML content and attributes.
pub fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o += "&amp;",
            '<' => o += "&lt;",
            '>' => o += "&gt;",
            '"' => o += "&quot;",
            '\'' => o += "&#39;",
            _ => o.push(c),
        }
    }
    o
}

/// A number with about four significant digits, plain or in e-notation.
pub fn num(v: f64) -> String {
    if !v.is_finite() {
        return if v.is_nan() {
            "NaN".into()
        } else if v > 0.0 {
            "∞".into()
        } else {
            "−∞".into()
        };
    }
    let a = v.abs();
    if a == 0.0 {
        return "0".into();
    }
    if !(1e-3..1e6).contains(&a) {
        return format!("{v:.3e}");
    }
    let decimals = (3 - a.log10().floor() as i32).max(0) as usize;
    format!("{v:.decimals$}")
}

pub fn opt(v: Option<f64>) -> String {
    v.map(num).unwrap_or_else(|| "–".into())
}

/// Seconds as "12.3 s", "4 min 05 s" or "2 h 03 min".
pub fn duration(s: f64) -> String {
    if !s.is_finite() || s < 0.0 {
        return "–".into();
    }
    if s < 60.0 {
        format!("{} s", num(s))
    } else if s < 3600.0 {
        format!("{} min {:02} s", (s / 60.0).floor(), (s % 60.0).round() as u64 % 60)
    } else {
        format!("{} h {:02} min", (s / 3600.0).floor(), ((s % 3600.0) / 60.0).floor())
    }
}

pub const CSS: &str = r#"
:root{--bg:#fbfbfa;--fg:#1d2125;--muted:#5d6670;--line:#dfe2e5;--card:#fff;--accent:#1f6feb;
--green:#1a7f37;--yellow:#b58100;--red:#cf222e;--grey:#8c959f;color-scheme:light dark}
@media (prefers-color-scheme:dark){:root{--bg:#111418;--fg:#e6e8ea;--muted:#9aa4ad;--line:#2d333b;--card:#181c21;--accent:#58a6ff;
--green:#3fb950;--yellow:#d29922;--red:#f85149;--grey:#6e7681}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
a{color:var(--accent)}main{max-width:980px;margin:0 auto;padding:24px 16px 64px}h1{font-size:26px;margin:0 0 4px}h2{font-size:19px;margin:36px 0 10px;padding-bottom:4px;border-bottom:1px solid var(--line)}
h3{font-size:15px;margin:18px 0 6px}.muted{color:var(--muted)}.small{font-size:13px}
.software-icon{vertical-align:-3px;margin-right:4px}
.badge{display:inline-block;padding:2px 10px;border-radius:999px;font-weight:600;font-size:13px;border:1px solid currentColor}
.b-preview{color:var(--yellow)}.b-draft{color:var(--accent)}.b-verified{color:var(--green)}.b-failed{color:var(--red)}
.notice{margin:12px 0;padding:10px 14px;border-left:4px solid var(--yellow);background:var(--card);border-radius:4px}.notice.warn{border-left-color:var(--red)}.bar{height:6px;background:var(--line);border-radius:3px;margin-top:6px;max-width:260px}.bar i{display:block;height:100%;border-radius:3px}
.cards{display:grid;grid-template-columns:repeat(auto-fill,minmax(210px,1fr));gap:10px;margin:12px 0}
.card{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 12px}.card .k{font-size:12px;color:var(--muted)}.card .v{font-size:20px;font-weight:600}
table{border-collapse:collapse;width:100%;background:var(--card);font-size:14px}th,td{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line);vertical-align:top}
th{font-size:12px;text-transform:uppercase;letter-spacing:.03em;color:var(--muted)}th.nc{text-transform:none}th.n,td.n{text-align:right}td.n{font-variant-numeric:tabular-nums;white-space:nowrap}
td.under{padding-left:24px}.kv th{width:32%;font-size:13px;font-weight:500;text-transform:none;letter-spacing:0}.kv td.who{width:16%}.set th{width:22%}.set th:first-child{width:40%}
.wrap{overflow-x:auto}.dot{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px;vertical-align:baseline}
.l-green{background:var(--green)}.l-yellow{background:var(--yellow)}.l-red{background:var(--red)}.l-grey{background:var(--grey)}
.src{font-size:12px;padding:1px 7px;border-radius:4px;border:1px solid var(--line);white-space:nowrap}.src.auto{color:var(--accent);border-color:var(--accent)}
.rule{font-size:12px;color:var(--muted)}.sev-error{color:var(--red);font-weight:600}.sev-warning{color:var(--yellow);font-weight:600}
svg.plot{width:100%;height:auto;background:var(--card);border:1px solid var(--line);border-radius:6px}
svg .grid{stroke:var(--line);stroke-width:1}svg .frame{fill:none;stroke:var(--muted);stroke-width:1}svg .tick,svg .axis{fill:var(--muted);font-size:12px}
svg .line{fill:none;stroke-width:1.6;stroke-linejoin:round}svg .pt{fill:var(--card);stroke-width:2}
.legend{display:flex;flex-wrap:wrap;gap:14px;font-size:13px;margin:6px 0 0}.sw{display:inline-block;width:14px;height:3px;margin-right:6px;vertical-align:middle}
.sw.da{-webkit-mask:repeating-linear-gradient(90deg,#000 0 5px,#0000 5px 9px);mask:repeating-linear-gradient(90deg,#000 0 5px,#0000 5px 9px)}
figure{margin:12px 0}figure img{max-width:100%;border:1px solid var(--line);border-radius:6px}figcaption{font-size:13px;color:var(--muted)}
nav.toc{font-size:14px;margin:16px 0}nav.toc a{margin-right:14px;text-decoration:none}
tr.hl td{background:color-mix(in srgb,var(--red) 10%,transparent)}code{font-size:12px;word-break:break-all}
@media print{:root{--bg:#fff;--card:#fff}body{font-size:12px}nav.toc{display:none}h2{break-after:avoid}figure,svg.plot,table{break-inside:avoid}}
"#;

/// The curves' colours, light and dark: those of a plot drawn as a picture.
fn curve_colours() -> String {
    use crate::plot::{PALETTE, PALETTE_DARK};
    let vars = |p: &[[u8; 3]]| p.iter().enumerate().map(|(i, c)| format!("--c{i}:{};", fluidcraft_case::plotstyle::colour_hex(*c))).collect::<String>();
    let classes: String = (0..PALETTE.len()).map(|i| format!(".c{i}{{stroke:var(--c{i});background:var(--c{i})}}")).collect();
    format!(":root{{{}}}\n@media (prefers-color-scheme:dark){{:root{{{}}}}}\n{classes}\n", vars(&PALETTE), vars(&PALETTE_DARK))
}

fn dot(l: Light) -> String {
    let c = match l {
        Light::Green => "green",
        Light::Yellow => "yellow",
        Light::Red => "red",
        Light::Grey => "grey",
    };
    format!("<span class=\"dot l-{c}\"></span>")
}

fn light_cell(lang: Lang, l: Light) -> String {
    dot(l) + text::light(lang, l)
}

fn health_cell(lang: Lang, l: Light) -> String {
    let k = match l {
        Light::Green => "ok",
        Light::Yellow => "near_limit",
        Light::Red => "over_limit",
        Light::Grey => "no_data",
    };
    dot(l) + t(lang, k)
}

fn with_unit(v: &str, u: &str) -> String {
    if u.is_empty() {
        esc(v)
    } else {
        format!("{} {}", esc(v), esc(u))
    }
}

/// A time stamp to the minute, to read: "2026-12-23 12:12 UTC" (the QA stamp has it whole).
fn minute(generated: &str) -> String {
    match (generated.split_once('T'), generated.ends_with('Z')) {
        (Some((day, time)), true) => format!("{day} {} UTC", time.get(..5).unwrap_or(time)),
        _ => generated.into(),
    }
}

/// The opening of a report page: doctype, title and styles.
pub fn head(title: &str, lang: Lang) -> String {
    let l = if lang == Lang::Nb { "nb" } else { "en" };
    let icon = icon_data_url();
    format!("<!doctype html><html lang=\"{l}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><meta name=\"generator\" content=\"FluidCraft\"><link rel=\"icon\" type=\"image/svg+xml\" sizes=\"16x16\" href=\"{icon}\"><title>{}</title><style>{CSS}{}</style></head><body><main>", esc(title), curve_colours())
}

pub const FOOT: &str = "</main></body></html>\n";

pub(crate) fn software_attribution(software: &str) -> String {
    if software == "FluidCraft" {
        let icon = icon_data_url();
        return format!("<img class=\"software-icon\" src=\"{icon}\" width=\"14\" height=\"14\" alt=\"\">FluidCraft");
    }
    esc(software)
}

/// The source column of a setting: a chip, and the rule with its inputs for auto values.
fn source_cell(lang: Lang, r: &Resolved<String>) -> String {
    let lock = if r.locked && r.source != Source::User { format!(" <span class=\"src\">{}</span>", t(lang, "locked")) } else { String::new() };
    match &r.source {
        Source::User => format!("<span class=\"src\">{}</span>", t(lang, "user")),
        s if source::is_default(s) => format!("<span class=\"src\">{}</span>{lock}", t(lang, "default")),
        Source::Auto { rule, formula, inputs } => {
            let ins = inputs.iter().map(|i| format!("{} = {}", esc(&i.name), esc(&i.value))).collect::<Vec<_>>().join(", ");
            let ins = if ins.is_empty() { String::new() } else { format!(" ({ins})") };
            format!("<span class=\"src auto\" title=\"{}\">auto</span>{lock}<div class=\"rule\">{}{ins}</div>", esc(rule), esc(formula))
        }
    }
}

/// A number of things, its digits in threes from five of them on: "66 656".
pub fn count(n: usize) -> String {
    let digits = n.to_string();
    if digits.len() < 5 {
        return digits;
    }
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push('\u{a0}');
        }
        out.push(c);
    }
    out
}

/// The "Run" section: a small table for each group, the numerics with who chose each value.
fn run_html(lang: Lang, d: &RunDetails) -> String {
    format!("<h2 id=\"run\">{}</h2>{}", t(lang, "run"), groups_html(lang, &d.groups))
}

/// Groups of rows, each a table with its heading.
fn groups_html(lang: Lang, groups: &[RunGroup]) -> String {
    let mut o = String::new();
    for g in groups.iter().filter(|g| !g.rows.is_empty()) {
        o += &format!("<h3>{}</h3><div class=\"wrap\"><table class=\"kv\">", esc(&g.title));
        for row in &g.rows {
            let who = match row.yours {
                Some(true) => format!("<td class=\"who\"><span class=\"src\">{}</span></td>", t(lang, "yours")),
                Some(false) => format!("<td class=\"who\"><span class=\"src auto\">{}</span></td>", t(lang, "automatic")),
                None => String::new(),
            };
            o += &format!("<tr><th>{}</th><td>{}</td>{who}</tr>", esc(&row.name), esc(&row.value));
        }
        o += "</table></div>";
    }
    o
}

/// The whole report as an HTML page.
pub fn render(r: &Report) -> String {
    let lang = r.lang;
    let mut o = head(&r.title, lang);
    let (fname, fnote) = text::fidelity(lang, r.fidelity);
    // how far to trust the results: nothing to say of a case that has none
    let badge = match r.fidelity {
        _ if r.goals.is_empty() => String::new(),
        _ if r.run.state == "failed" || r.run.wrong => {
            format!("<span class=\"badge b-failed\">{}</span> ", t(lang, if r.run.wrong { "run_wrong" } else { "run_failed" }))
        }
        f => {
            let class = match f {
                Fidelity::Preview => "b-preview",
                Fidelity::Draft => "b-draft",
                Fidelity::Verified => "b-verified",
            };
            format!("<span class=\"badge {class}\" title=\"{}\">{}</span> ", esc(fnote), esc(fname))
        }
    };
    o += &format!("<h1>{}</h1>", esc(&r.title));
    o += &format!("<p>{badge}<span class=\"muted small\">{} {} · {}</span></p>", software_attribution(&r.stamp.software), esc(&r.stamp.version), esc(&minute(&r.stamp.generated)));
    for n in &r.notices {
        o += &format!("<div class=\"notice\">{}</div>", esc(n));
    }
    // what is wrong stands at the end of the page, and is told here
    let count = |s: Severity| r.findings.iter().filter(|f| f.severity == s).count();
    let (errors, warnings) = (count(Severity::Error), count(Severity::Warning));
    if errors + warnings > 0 {
        o += &format!("<div class=\"notice warn\"><a href=\"#findings\">{}</a></div>", text::problems(lang, errors, warnings));
    }
    let mut toc = vec![("results", t(lang, "results"))];
    if !r.figures.is_empty() {
        toc.push(("scenes", t(lang, "scenes")));
    }
    if r.panels.is_some() {
        toc.push(("panels", t(lang, "panels")));
    }
    if !r.health.is_empty() {
        toc.push(("health", t(lang, "health")));
    }
    if r.resolution.is_some() {
        toc.push(("resolution", t(lang, "resolution")));
    }
    if !r.uncertainty.is_empty() {
        toc.push(("uncertainty", t(lang, "uncertainty")));
    }
    toc.push(("setup", t(lang, "setup")));
    if r.run_details.is_some() {
        toc.push(("run", t(lang, "run")));
    }
    toc.push(("settings", t(lang, "settings")));
    if !r.plots.is_empty() {
        toc.push(("convergence", t(lang, "convergence")));
    }
    toc.push(("findings", t(lang, "findings")));
    toc.push(("qa", t(lang, "qa")));
    o += "<nav class=\"toc\">";
    for (id, name) in &toc {
        o += &format!("<a href=\"#{id}\">{}</a>", esc(name));
    }
    o += "</nav>";

    // results first: what the reader came for
    o += &format!("<h2 id=\"results\">{}</h2>", t(lang, "results"));
    if r.goals.is_empty() {
        o += &format!("<p class=\"muted\">{}</p>", t(lang, "no_goals"));
    } else {
        // when in the run: a steady run counts iterations, and what a value passes through on the
        // way to the answer is no peak
        let at = |v: Option<f64>| if r.run.steady { format!("{} {}", t(lang, "iteration"), opt(v)) } else { format!("{} s", opt(v)) };
        o += "<div class=\"cards\">";
        for g in r.goals.iter().filter(|g| !g.detail) {
            let (v, sub) = match &g.standing {
                _ if g.transient => (with_unit(&opt(g.stats.peak), &g.unit), format!("{} @ {}", t(lang, "peak"), at(g.stats.peak_at))),
                Some(s) => (esc(&s.value), dot(g.stats.light) + &esc(&s.short)),
                None => (with_unit(&opt(g.stats.mean), &g.unit), light_cell(lang, g.stats.light)),
            };
            o += &format!("<div class=\"card\"><div class=\"k\">{}</div><div class=\"v\">{v}</div><div class=\"small\">{sub}</div></div>", esc(&g.name));
        }
        o += "</div>";
        let peaks = !r.run.steady || r.goals.iter().any(|g| g.transient);
        o += &format!("<div class=\"wrap\"><table><tr><th>{}</th>", t(lang, "result"));
        for k in ["value", "mean", "range"].into_iter().chain(peaks.then_some("peak")) {
            o += &format!("<th class=\"n\">{}</th>", t(lang, k));
        }
        o += &format!("<th>{}</th></tr>", t(lang, "status"));
        for g in &r.goals {
            let s = &g.stats;
            let peak = match (s.peak, s.peak_at) {
                (Some(p), Some(_)) => format!("{} @ {}", num(p), at(s.peak_at)),
                _ => "–".into(),
            };
            let (mean, range) = match (s.min, s.max) {
                (Some(a), Some(b)) if !g.transient => (opt(s.mean), format!("{} … {}", num(a), num(b))),
                _ => ("–".into(), "–".into()),
            };
            let (value, status) = match &g.standing {
                _ if g.transient => (with_unit(&opt(s.peak), &g.unit), t(lang, "transient_goal").to_string()),
                Some(x) => (esc(&x.value), dot(s.light) + &esc(&x.sentence)),
                None => (with_unit(&opt(s.mean), &g.unit), format!("{}<div class=\"rule\">{}</div>", light_cell(lang, s.light), esc(&s.rule.describe(lang == Lang::Nb)))),
            };
            let def = if g.definition.is_empty() { String::new() } else { format!("<div class=\"rule\">{}</div>", esc(&g.definition)) };
            let under = if g.detail { " class=\"under\"" } else { "" };
            o += &format!("<tr><td{under}>{}{def}</td><td class=\"n\"><b>{value}</b></td><td class=\"n\">{}</td><td class=\"n\">{}</td>", esc(&g.name), esc(&mean), esc(&range));
            if peaks {
                o += &format!("<td class=\"n\">{}</td>", esc(&peak));
            }
            o += &format!("<td>{status}</td></tr>");
        }
        o += &format!("</table></div><p class=\"muted small\">{}</p>", t(lang, "goals_note"));
    }

    // the pictures belong to what was found
    if !r.figures.is_empty() {
        o += &format!("<h2 id=\"scenes\">{}</h2>", t(lang, "scenes"));
        for f in &r.figures {
            let b64 = base64::engine::general_purpose::STANDARD.encode(&f.png);
            o += &format!("<figure><img alt=\"{0}\" src=\"data:image/png;base64,{b64}\"><figcaption>{0}</figcaption></figure>", esc(&f.caption));
        }
    }
    if let Some(p) = &r.panels {
        o += &panels_html(lang, p);
    }
    if !r.health.is_empty() {
        o += &format!(
            "<h2 id=\"health\">{}</h2><div class=\"wrap\"><table><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th></tr>",
            t(lang, "health"),
            t(lang, "check"),
            t(lang, "value"),
            t(lang, "limit"),
            t(lang, "status")
        );
        for h in &r.health {
            o += &format!(
                "<tr><td>{}<div class=\"rule\">{}</div></td><td class=\"n\">{}</td><td class=\"n\">{}</td><td>{}</td></tr>",
                esc(&h.name),
                esc(&h.rule),
                esc(&h.value),
                esc(&h.limit),
                health_cell(lang, h.light)
            );
        }
        o += "</table></div>";
    }

    if let Some(res) = &r.resolution {
        o += &resolution_html(lang, res);
    }
    if !r.uncertainty.is_empty() {
        o += &uncertainty_html(lang, &r.uncertainty);
    }
    o += &format!("<h2 id=\"setup\">{}</h2><div class=\"wrap\"><table class=\"kv\">", t(lang, "setup"));
    for (k, v) in &r.summary {
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", esc(k), esc(v));
    }
    let run = &r.run;
    o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "state"), esc(text::state(lang, &run.state)));
    if let Some(why) = &run.reason {
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "reason"), esc(why));
    }
    let ran = run.state != t(lang, "not_run");
    if ran && run.steady {
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "iterations"), self::count(run.steps));
    } else if ran {
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "steps"), self::count(run.steps));
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "sim_time"), duration(run.simulated_time_s));
    }
    if ran {
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "wall_time"), duration(run.wall_time_s));
    }
    if let Some(f) = &run.stored {
        o += &format!("<tr><th>{}</th><td><code>{}</code></td></tr>", t(lang, "stored_run"), esc(f));
    }
    if !run.device.is_empty() {
        o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "device"), esc(&run.device));
    }
    o += "</table></div>";
    o += &groups_html(lang, &r.described);

    if let Some(d) = &r.run_details {
        o += &run_html(lang, d);
    }

    o += &format!("<h2 id=\"settings\">{}</h2><p class=\"muted small\">{}</p>", t(lang, "settings"), t(lang, "settings_note"));
    let mut groups: Vec<&str> = vec![];
    for s in &r.settings {
        if !groups.contains(&s.group.as_str()) {
            groups.push(&s.group);
        }
    }
    for g in groups {
        o += &format!(
            "<h3>{}</h3><div class=\"wrap\"><table class=\"set\"><tr><th>{}</th><th class=\"n\">{}</th><th>{}</th></tr>",
            esc(g),
            t(lang, "setting"),
            t(lang, "value"),
            t(lang, "source")
        );
        for s in r.settings.iter().filter(|s| s.group == g) {
            let help = if s.help.is_empty() { String::new() } else { format!("<div class=\"rule\">{}</div>", esc(&s.help)) };
            o += &format!("<tr><td>{}{help}</td><td class=\"n\">{}</td><td>{}</td></tr>", esc(&s.name), with_unit(&s.value.value, &s.unit), source_cell(lang, &s.value));
        }
        o += "</table></div>";
    }

    if !r.plots.is_empty() {
        o += &format!("<h2 id=\"convergence\">{}</h2>", t(lang, "convergence"));
        for p in &r.plots {
            o += &format!("<h3>{}</h3>{}", esc(&crate::plot::title(p)), crate::plot::svg(p));
        }
    }

    o += &format!("<h2 id=\"findings\">{}</h2>", t(lang, "findings"));
    if r.findings.is_empty() {
        o += &format!("<p class=\"muted\">{}</p>", t(lang, "no_findings"));
    } else {
        o += "<ul>";
        let mut f: Vec<&Finding> = r.findings.iter().collect();
        f.sort_by_key(|f| f.severity);
        for x in f {
            let cls = match x.severity {
                Severity::Error => "sev-error",
                Severity::Warning => "sev-warning",
                Severity::Info => "muted",
            };
            let fix = x.fix.as_ref().map(|f| format!("<br><span class=\"small\">{}: {}</span>", t(lang, "fix"), esc(f))).unwrap_or_default();
            o += &format!("<li><span class=\"{cls}\">{}</span>: {}{fix}</li>", text::severity(lang, x.severity), esc(&x.message));
        }
        o += "</ul>";
    }
    if !r.accepted.is_empty() {
        o += &format!("<h3>{}</h3><ul>", t(lang, "accepted"));
        for a in &r.accepted {
            o += &format!("<li>{} ({}): {}</li>", esc(&a.advice), esc(&a.at), esc(&a.reason));
        }
        o += "</ul>";
    }

    let st = &r.stamp;
    o += &format!("<h2 id=\"qa\">{}</h2><div class=\"wrap\"><table class=\"kv\">", t(lang, "qa"));
    o += &format!("<tr><th>{}</th><td>{} {}</td></tr>", t(lang, "software"), esc(&st.software), esc(&st.version));
    o += &format!("<tr><th>{}</th><td>{}</td></tr>", t(lang, "generated"), esc(&st.generated));
    if let Some(c) = &st.case_file {
        o += &format!("<tr><th>{}</th><td><code>{}</code></td></tr>", t(lang, "case_file"), esc(c));
    }
    for p in &st.part_files {
        o += &format!("<tr><th>{}</th><td><code>{}</code></td></tr>", t(lang, "part_file"), esc(p));
    }
    o += &format!("<tr><th>{}</th><td><code>{}</code></td></tr>", t(lang, "input_hash"), esc(&st.input_hash));
    o += "</table></div>";
    o += &format!("<p class=\"muted small\">{}</p>", t(lang, "reproduce"));
    o += FOOT;
    o
}

/// The resolution section: verdict, criteria with a bar each, then the scales with sources.
pub fn resolution_html(lang: Lang, r: &crate::resolution::Resolution) -> String {
    let mut o =
        format!("<h2 id=\"resolution\">{}</h2><div class=\"notice\">{}</div><p class=\"muted small\">{}</p>", t(lang, "resolution"), esc(&r.verdict), t(lang, "resolution_note"));
    o += &format!(
        "<div class=\"wrap\"><table><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th></tr>",
        t(lang, "criterion"),
        t(lang, "requires"),
        t(lang, "grid_has"),
        t(lang, "factor")
    );
    for c in &r.criteria {
        // bar: full when met, shorter the further off (log scale up to 100×)
        let fill = if c.ratio <= 1.0 { 100.0 } else { (100.0 * (1.0 - c.ratio.log10() / 2.0)).clamp(4.0, 96.0) };
        let col = match c.light {
            Light::Green => "green",
            Light::Yellow => "yellow",
            Light::Red => "red",
            Light::Grey => "grey",
        };
        let factor =
            if c.ratio <= 1.0 { format!("<span class=\"dot l-green\"></span>{}", t(lang, "met")) } else { format!("<span class=\"dot l-{col}\"></span>{}×", num(c.ratio)) };
        o += &format!(
            "<tr><td><b>{}</b><div class=\"rule\">{}</div><div class=\"bar\"><i style=\"width:{fill:.0}%;background:var(--{col})\"></i></div></td><td class=\"n\">{}<div class=\"rule\">{}</div></td><td class=\"n\">{}</td><td class=\"n\">{factor}</td></tr>",
            esc(&c.name),
            esc(&c.purpose),
            esc(&c.required),
            esc(&c.formula),
            esc(&c.actual)
        );
    }
    o += "</table></div>";
    o += &format!("<h3>{}</h3><div class=\"wrap\"><table><tr><th>{}</th><th>{}</th><th>{}</th></tr>", t(lang, "scales"), t(lang, "setting"), t(lang, "value"), t(lang, "source"));
    for s in &r.scales {
        o += &format!("<tr><td>{}</td><td class=\"n\">{}</td><td>{}</td></tr>", esc(&s.name), with_unit(&s.value.value, &s.unit), source_cell(lang, &s.value));
    }
    o += "</table></div>";
    if let Some(f) = &r.field {
        o += &format!("<h3>{}</h3><div class=\"notice\">{}{}</div><p class=\"muted small\">{}</p>", t(lang, "res_field"), dot(f.light), esc(&f.verdict), esc(&f.rule));
        o += &format!(
            "<div class=\"wrap\"><table><tr><th>{}</th><th class=\"nc\">Δx</th><th>{}</th><th class=\"nc\">Δx/η p50</th><th class=\"nc\">p90</th><th class=\"nc\">p99</th><th class=\"nc\">{}</th></tr>",
            t(lang, "res_level"),
            t(lang, "res_cells"),
            t(lang, "res_dns_share")
        );
        for l in &f.levels {
            o += &format!(
                "<tr><td>{}{}</td><td class=\"n\">{} m</td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{:.0} %</td></tr>",
                dot(l.light),
                l.level,
                num(l.dx),
                l.cells,
                num(l.ratio[0]),
                num(l.ratio[1]),
                num(l.ratio[2]),
                100.0 * l.dns_share
            );
        }
        o += &format!(
            "<tr><th>{}{}</th><td></td><td></td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{:.0} %</td></tr></table></div>",
            dot(f.light),
            t(lang, "res_all"),
            num(f.overall[0]),
            num(f.overall[1]),
            num(f.overall[2]),
            100.0 * f.dns_share
        );
    }
    o
}

/// The uncertainty section: one row per goal with value ± U and how it was estimated.
pub fn uncertainty_html(lang: Lang, v: &[crate::uncertainty::Estimate]) -> String {
    use crate::uncertainty::Convergence;
    let mut o = format!("<h2 id=\"uncertainty\">{}</h2><p class=\"muted small\">{}</p>", t(lang, "uncertainty"), t(lang, "uncertainty_note"));
    o += &format!(
        "<div class=\"wrap\"><table><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th><th>{}</th><th>{}</th></tr>",
        t(lang, "goal"),
        t(lang, "value"),
        t(lang, "u_total"),
        t(lang, "extrapolated"),
        t(lang, "order"),
        t(lang, "status")
    );
    // (the same for every value more often than not: then it is told once, under the table)
    let same = v.windows(2).all(|w| w[0].rule == w[1].rule);
    for e in v {
        let rule = if same { String::new() } else { format!("<div class=\"rule\">{}</div>", esc(&text::rule(lang, &e.rule))) };
        let u = match (e.u, e.u_rel) {
            (Some(u), Some(r)) => format!("± {} ({} %)", with_unit(&num(u), &e.unit), num(r * 100.0)),
            _ => "–".into(),
        };
        let conv = t(
            lang,
            match e.convergence {
                Convergence::Monotonic => "monotonic",
                Convergence::Oscillatory => "oscillatory",
                Convergence::Divergent => "divergent",
                Convergence::Converged => "conv_same",
                Convergence::TwoGrids => "two_grids",
            },
        );
        let col = match e.light {
            Light::Green => "green",
            Light::Yellow => "yellow",
            Light::Red => "red",
            Light::Grey => "grey",
        };
        o += &format!(
            "<tr><td>{}{rule}</td><td class=\"n\">{}</td><td class=\"n\"><b>{u}</b></td><td class=\"n\">{}</td><td class=\"n\">{}</td><td><span class=\"dot l-{col}\"></span>{conv}</td></tr>",
            esc(&e.goal),
            with_unit(&num(e.value), &e.unit),
            e.extrapolated.map(|x| with_unit(&num(x), &e.unit)).unwrap_or_else(|| "–".into()),
            opt(e.order)
        );
    }
    o += "</table></div>";
    match v.first().filter(|_| same) {
        Some(e) => o + &format!("<p class=\"muted small\">{}: {}</p>", t(lang, "worked_out"), esc(&text::rule(lang, &e.rule))),
        None => o,
    }
}

fn panels_html(lang: Lang, p: &crate::sections::PanelSection) -> String {
    let mut o = format!("<h2 id=\"panels\">{}</h2>", t(lang, "panels"));
    if let Some(w) = p.rows.first().filter(|w| w.peak.is_finite()) {
        o += &format!(
            "<div class=\"cards\"><div class=\"card\"><div class=\"k\">{}</div><div class=\"v\">{}</div><div class=\"small\">{} kPa @ {} s</div></div></div>",
            t(lang, "worst_panel"),
            esc(&w.name),
            num(w.peak / 1e3),
            num(w.t_peak)
        );
    }
    o += &format!(
        "<div class=\"wrap\"><table><tr><th>{}</th><th>{} [kPa]</th><th>{} [s]</th><th>{} [ms]</th><th>{} [m²]</th></tr>",
        t(lang, "panel"),
        t(lang, "peak_p"),
        t(lang, "at"),
        t(lang, "rise"),
        t(lang, "wet_area")
    );
    for (i, r) in p.rows.iter().enumerate() {
        let hl = if i == 0 && r.peak.is_finite() && p.rows.len() > 1 { " class=\"hl\"" } else { "" };
        if r.peak.is_finite() {
            o += &format!(
                "<tr{hl}><td>{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td><td class=\"n\">{}</td></tr>",
                esc(&r.name),
                num(r.peak / 1e3),
                num(r.t_peak),
                r.rise_time.map(|x| num(x * 1e3)).unwrap_or_else(|| "–".into()),
                num(r.area_at_peak)
            );
        } else {
            o += &format!("<tr><td>{}</td><td colspan=\"4\" class=\"muted\">{}</td></tr>", esc(&r.name), t(lang, "dry"));
        }
    }
    o += "</table></div>";
    for n in &p.notes {
        o += &format!("<p class=\"muted small\">{}</p>", esc(n));
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert_eq!(num(0.0), "0");
        assert_eq!(num(1.23456), "1.235");
        assert_eq!(num(123.456), "123.5");
        assert_eq!(num(12345.6), "12346");
        assert_eq!(num(2.5e-5), "2.500e-5");
        assert_eq!(num(-0.0421), "-0.04210");
        assert_eq!(duration(75.0), "1 min 15 s");
        assert_eq!(duration(7380.0), "2 h 03 min");
    }

    #[test]
    fn embeds_shared_icon() {
        let page = head("Example", Lang::En);
        let favicon = page.split_once("href=\"data:image/svg+xml;base64,").unwrap().1.split_once('"').unwrap().0;
        let svg = base64::engine::general_purpose::STANDARD.decode(favicon).unwrap();
        assert_eq!(svg.as_slice(), include_bytes!("../../site/assets/app-16.svg"));

        let attribution = software_attribution("FluidCraft");
        assert!(attribution.contains(favicon));
        assert!(attribution.ends_with("alt=\"\">FluidCraft"));
        assert_eq!(software_attribution("Other & Co."), "Other &amp; Co.");
    }

    /// A page with one result split by surface, a picture, a warning and a setting.
    fn page(steady: bool, lang: Lang) -> Report {
        let (t, y): (Vec<f64>, Vec<f64>) = (0..100).map(|i| (i as f64, 2.0 + (-(i as f64) / 5.0).exp())).unzip();
        let mut drag = Goal::steady("Drag", "N", "", &t, &y);
        drag.standing = Some(Standing { value: "2.000 N".into(), short: "settled".into(), sentence: "Settled: it moved by less than 0.1 %.".into() });
        let front = Goal { name: "Drag: Front".into(), detail: true, ..drag.clone() };
        Report {
            title: "Two balls".into(),
            lang,
            run: RunInfo { state: "finished".into(), steps: 100, steady, simulated_time_s: 75.0, ..Default::default() },
            settings: vec![Setting::new("Physics", "Speed", "10", "m/s", Source::User)],
            goals: vec![drag, front],
            figures: vec![Figure { caption: "The wake".into(), png: vec![1, 2, 3] }],
            findings: vec![Finding { severity: Severity::Warning, message: "A coarse wall".into(), fix: None }],
            accepted: vec![Accepted { advice: "Thicker layers".into(), at: "Wall".into(), reason: "a trend is enough".into() }],
            ..Default::default()
        }
    }

    #[test]
    fn what_was_found_comes_first_and_what_is_wrong_is_told_at_the_top() {
        let html = render(&page(true, Lang::En));
        let at = |what: &str| html.find(what).unwrap_or_else(|| panic!("no {what:?}"));
        // one line under the title leads to the warnings at the end of the page
        assert!(at("<a href=\"#findings\">1 warning</a></div>") < at("id=\"results\""));
        assert!(at("id=\"results\"") < at("The wake") && at("The wake") < at("id=\"setup\"") && at("id=\"setup\"") < at("id=\"findings\""));
        assert!(html.contains("Advice set aside, with the reason</h3><ul><li>Thicker layers (Wall): a trend is enough</li>"));
        // with nothing wrong, no such line
        let clean = render(&Report { findings: vec![], ..page(true, Lang::En) });
        assert!(!clean.contains("notice warn"));
    }

    #[test]
    fn a_steady_run_counts_iterations_and_has_no_time_or_peak() {
        let (steady, in_time) = (render(&page(true, Lang::En)), render(&page(false, Lang::En)));
        assert!(steady.contains("<th>Iterations</th><td>100</td>") && !steady.contains("Simulated time") && !steady.contains(">Peak<"), "{steady}");
        assert!(in_time.contains("<th>Time steps</th><td>100</td>") && in_time.contains("<th>Simulated time</th><td>1 min 15 s</td>") && in_time.contains(">Peak<"));
        assert!(in_time.contains("2.135 @ 10.00 s"), "the largest value after the start-up, and when it was");
        let nb = render(&page(true, Lang::Nb));
        assert!(nb.contains("<th>Iterasjoner</th><td>100</td>") && nb.contains("<td>ferdig</td>") && nb.contains(">1 advarsel</a>"));
    }

    #[test]
    fn what_is_simulated_has_tables_of_its_own_under_the_set_up() {
        let row = |name: &str, value: &str, yours| RunRow { name: name.into(), value: value.into(), yours };
        let described = vec![
            RunGroup { title: "Physics".into(), rows: vec![row("Turbulence model", "Laminar", Some(true))] },
            RunGroup { title: "Boundaries".into(), rows: vec![row("Inlet", "inlet, 5 m/s along +X", None)] },
            RunGroup { title: "Solids".into(), rows: vec![] },
        ];
        let html = render(&Report { described, ..page(true, Lang::En) });
        let at = |what: &str| html.find(what).unwrap_or_else(|| panic!("no {what:?}"));
        assert!(at("id=\"setup\"") < at("<h3>Physics</h3>") && at("<h3>Physics</h3>") < at("<h3>Boundaries</h3>") && at("<h3>Boundaries</h3>") < at("id=\"settings\""));
        assert!(html.contains("<th>Turbulence model</th><td>Laminar</td><td class=\"who\"><span class=\"src\">yours</span>"));
        assert!(html.contains("<th>Inlet</th><td>inlet, 5 m/s along +X</td></tr>") && !html.contains("<h3>Solids</h3>"));
    }

    #[test]
    fn a_case_that_has_not_been_run_has_counted_nothing() {
        for (lang, state, counted) in [
            (Lang::En, "not run", ["Iterations", "Time steps", "Simulated time", "Wall-clock time"]),
            (Lang::Nb, "ikke kjørt", ["Iterasjoner", "Tidssteg", "Simulert tid", "Klokketid"]),
        ] {
            let html = render(&Report { run: RunInfo { state: state.into(), ..Default::default() }, goals: vec![], ..page(true, lang) });
            assert!(html.contains(&format!("<td>{state}</td>")), "{html}");
            assert!(counted.iter().all(|c| !html.contains(&format!("<th>{c}</th>"))), "{html}");
        }
        // what a run has counted has its digits in threes
        let long = RunInfo { steps: 66_656, ..page(true, Lang::En).run };
        assert!(render(&Report { run: long, ..page(true, Lang::En) }).contains("<th>Iterations</th><td>66\u{a0}656</td>"));
        assert_eq!([0, 9999, 10_000, 1_427_930].map(count), ["0", "9999", "10\u{a0}000", "1\u{a0}427\u{a0}930"]);
    }

    #[test]
    fn a_value_on_one_surface_is_a_row_under_its_report_and_no_card() {
        let html = render(&page(true, Lang::En));
        let (cards, table) = html.split_once("<table>").unwrap();
        assert_eq!(cards.matches("class=\"card\"").count(), 1);
        assert!(cards.contains("<div class=\"k\">Drag</div><div class=\"v\">2.000 N</div><div class=\"small\"><span class=\"dot l-green\"></span>settled</div>"));
        assert!(table.contains("<td class=\"under\">Drag: Front</td>") && table.contains("Settled: it moved by less than 0.1 %."));
    }

    #[test]
    fn the_badge_tells_how_far_to_trust_the_results() {
        let badge = |r: &Report| render(r).split_once("<h1>").unwrap().1.split_once("</p>").unwrap().0.to_string();
        let r = page(true, Lang::En);
        assert!(badge(&r).contains("b-preview") && badge(&r).contains(">Rough answer</span>"));
        // Draft is the name of a run's fidelity, which this is not
        assert!(badge(&Report { fidelity: Fidelity::Draft, ..r.clone() }).contains(">Not verified</span>"));
        assert!(badge(&Report { run: RunInfo { state: "failed".into(), ..r.run.clone() }, ..r.clone() }).contains("b-failed\">The run failed</span>"));
        assert!(!badge(&Report { goals: vec![], ..r }).contains("badge"), "nothing to trust in a case that was not run");
    }

    #[test]
    fn every_curve_has_a_colour_of_its_own() {
        let page = head("Curves", Lang::En);
        for i in 0..crate::plot::PALETTE.len() {
            assert!(page.contains(&format!(".c{i}{{stroke:var(--c{i});background:var(--c{i})}}")), "curve {i}");
            assert_eq!(page.matches(&format!("--c{i}:#")).count(), 2, "curve {i}, in light and in dark");
        }
    }

    #[test]
    fn a_time_stamp_reads_to_the_minute() {
        assert_eq!(minute("2026-12-23T12:12:41Z"), "2026-12-23 12:12 UTC");
        assert_eq!(minute("some day"), "some day");
    }

    #[test]
    fn escapes() {
        assert_eq!(esc("<a href=\"x\">&'"), "&lt;a href=&quot;x&quot;&gt;&amp;&#39;");
    }
}
