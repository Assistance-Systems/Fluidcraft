// SPDX-License-Identifier: AGPL-3.0-or-later
//! The grid-resolution check on its own:
//! `cargo run -p fluidcraft-report --example resolution_demo -- <U m/s> <L m> <ν m²/s> <Δx m> [out.html] [nb]`.

use fluidcraft_report::resolution::{assess, Inputs};
use fluidcraft_report::{html, Lang};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let f = |i: usize, d: f64| a.get(i).and_then(|s| s.parse().ok()).unwrap_or(d);
    let i = Inputs { speed: f(0, 10.0), length: f(1, 0.2), nu: f(2, 1.5e-5), dx: f(3, 0.2 / 128.0), integral: None, dissipation: None, wall_model: false };
    let out = a.get(4).cloned().unwrap_or_else(|| "resolution.html".into());
    let lang = if a.get(5).map(|s| s.as_str()) == Some("nb") { Lang::Nb } else { Lang::En };
    let r = assess(&i, lang == Lang::Nb);
    println!("{}", r.verdict);
    for c in &r.criteria {
        println!("  {:<45} needs {:<28} has {:<22} ×{:.3}", c.name, c.required, c.actual, c.ratio);
    }
    std::fs::write(&out, html::head("Resolution", lang) + &html::resolution_html(lang, &r) + html::FOOT).unwrap();
}
