// SPDX-License-Identifier: AGPL-3.0-or-later
//! `cargo xtask licenses`: THIRD_PARTY_LICENSES.txt for a package.
//!
//! Lists every crate compiled into the shipped programs (fluidcraft, fluidcraft-studio,
//! fluidcraft-mcp) for one target, with its licence expression and the licence and notice files
//! the crate ships (also in sub-folders, such as the font licences of `epaint_default_fonts`).
//! A crate that ships no licence file gets the standard text of each licence its expression
//! names, from `xtask/licenses/`. Fails when a crate has no licence expression, or names a
//! licence there is no text for, so a new dependency cannot slip into a package unnoticed.

use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// The programs a package ships.
const SHIPPED: [&str; 3] = ["fluidcraft", "fluidcraft-studio", "fluidcraft-mcp"];

/// Standard texts for crates that ship no licence file of their own.
const STANDARD: [(&str, &str); 4] = [
    ("MIT", include_str!("../licenses/MIT.txt")),
    ("Apache-2.0", include_str!("../licenses/Apache-2.0.txt")),
    ("BSL-1.0", include_str!("../licenses/BSL-1.0.txt")),
    ("Zlib", include_str!("../licenses/Zlib.txt")),
];

struct Crate {
    name: String,
    version: String,
    license: String,
    repository: String,
    authors: Vec<String>,
    files: Vec<PathBuf>,
}

pub fn main(args: &[String]) -> Result<bool, String> {
    let out = PathBuf::from(crate::opt(args, "--out").unwrap_or("target/THIRD_PARTY_LICENSES.txt"));
    let target = crate::opt(args, "--target");
    let crates = shipped_crates(target)?;
    let text = render(&crates)?;
    if let Some(d) = out.parent() {
        fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    fs::write(&out, text).map_err(|e| format!("{}: {e}", out.display()))?;
    println!("wrote {} ({} crates)", out.display(), crates.len());
    Ok(true)
}

fn shipped_crates(target: Option<&str>) -> Result<Vec<Crate>, String> {
    let mut cmd = Command::new(std::env::var("CARGO").unwrap_or_else(|_| "cargo".into()));
    cmd.args(["metadata", "--format-version", "1", "--locked"]).current_dir(crate::root());
    if let Some(t) = target {
        cmd.args(["--filter-platform", t]);
    }
    let o = cmd.output().map_err(|e| format!("cargo metadata: {e}"))?;
    if !o.status.success() {
        return Err(format!("cargo metadata failed: {}", String::from_utf8_lossy(&o.stderr)));
    }
    let m: Value = serde_json::from_slice(&o.stdout).map_err(|e| format!("cargo metadata: {e}"))?;
    let packages: BTreeMap<&str, &Value> = m["packages"].as_array().into_iter().flatten().filter_map(|p| Some((p["id"].as_str()?, p))).collect();
    let nodes: BTreeMap<&str, &Value> = m["resolve"]["nodes"].as_array().into_iter().flatten().filter_map(|n| Some((n["id"].as_str()?, n))).collect();
    let workspace: HashSet<&str> = m["workspace_members"].as_array().into_iter().flatten().filter_map(Value::as_str).collect();

    // walk normal (not build or dev) dependencies from the shipped programs
    let mut stack: Vec<&str> = workspace.iter().copied().filter(|id| packages.get(id).and_then(|p| p["name"].as_str()).is_some_and(|n| SHIPPED.contains(&n))).collect();
    if stack.len() != SHIPPED.len() {
        return Err(format!("expected the packages {SHIPPED:?} in the workspace"));
    }
    let mut seen = BTreeSet::new();
    while let Some(id) = stack.pop() {
        if !seen.insert(id) {
            continue;
        }
        for d in nodes.get(id).and_then(|n| n["deps"].as_array()).into_iter().flatten() {
            let normal = d["dep_kinds"].as_array().into_iter().flatten().any(|k| k["kind"].is_null());
            if let (true, Some(pkg)) = (normal, d["pkg"].as_str()) {
                stack.push(pkg);
            }
        }
    }

    let mut crates: Vec<Crate> = seen
        .into_iter()
        .filter(|id| !workspace.contains(id))
        .filter_map(|id| packages.get(id))
        .map(|p| {
            let dir = Path::new(p["manifest_path"].as_str().unwrap_or("")).parent().map(Path::to_path_buf).unwrap_or_default();
            let mut files = licence_files(&dir);
            if let Some(f) = p["license_file"].as_str() {
                let f = dir.join(f);
                if f.is_file() && !files.contains(&f) {
                    files.push(f);
                }
            }
            Crate {
                name: p["name"].as_str().unwrap_or("?").into(),
                version: p["version"].as_str().unwrap_or("?").into(),
                license: p["license"].as_str().unwrap_or("").into(),
                repository: p["repository"].as_str().unwrap_or("").into(),
                authors: p["authors"].as_array().into_iter().flatten().filter_map(Value::as_str).map(String::from).collect(),
                files,
            }
        })
        .collect();
    crates.extend(bundled());
    crates.sort_by(|a, b| (a.name.as_str(), a.version.as_str()).cmp(&(b.name.as_str(), b.version.as_str())));
    Ok(crates)
}

/// What the programs ship that is no crate: files of the repository, with their licence files.
fn bundled() -> Vec<Crate> {
    vec![Crate {
        name: "DejaVu Sans, a subset of its signs (fluidcraft-studio, studio/assets/fonts)".into(),
        version: "2.37".into(),
        license: "Bitstream-Vera".into(),
        repository: "https://dejavu-fonts.github.io/".into(),
        authors: vec!["Bitstream, Inc.".into(), "Tavmjong Bah".into(), "the DejaVu fonts team".into()],
        files: vec![crate::root().join("studio/assets/fonts/DejaVuSans-LICENSE.txt")],
    }]
}

/// Licence and notice files of a crate: in its folder, and one or two levels down (fonts/OFL.txt).
fn licence_files(dir: &Path) -> Vec<PathBuf> {
    fn is_licence(name: &str) -> bool {
        let n = name.to_ascii_lowercase();
        let stem = n.split('.').next().unwrap_or("");
        n.starts_with("licen")
            || n.starts_with("copying")
            || n.starts_with("notice")
            || n.starts_with("copyright")
            || n.ends_with("-license.txt")
            || n.ends_with("-licence.txt")
            || stem == "ofl"
            || stem == "ufl"
    }
    fn walk(dir: &Path, depth: usize, out: &mut Vec<PathBuf>) {
        // a font folder's .txt files are the fonts' licences (Hack-Regular.txt, OFL.txt)
        let in_fonts = dir.file_name().is_some_and(|n| n.eq_ignore_ascii_case("fonts"));
        let Ok(rd) = fs::read_dir(dir) else { return };
        let mut entries: Vec<_> = rd.flatten().map(|e| e.path()).collect();
        entries.sort();
        for p in entries {
            let name = p.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
            if p.is_dir() {
                if depth < 2 && !matches!(name.as_str(), "src" | "tests" | "benches" | "examples" | "target" | ".git") {
                    walk(&p, depth + 1, out);
                }
            } else if is_licence(&name) || (in_fonts && name.ends_with(".txt")) {
                out.push(p);
            }
        }
    }
    let mut out = vec![];
    walk(dir, 0, &mut out);
    out
}

/// The licence ids of an SPDX expression ("(MIT OR Apache-2.0) AND OFL-1.1" → MIT, Apache-2.0, OFL-1.1).
fn licence_ids(expr: &str) -> Vec<String> {
    expr.split(|c: char| c.is_whitespace() || c == '(' || c == ')' || c == '/').filter(|w| !w.is_empty() && !matches!(*w, "AND" | "OR" | "WITH")).map(String::from).collect()
}

fn render(crates: &[Crate]) -> Result<String, String> {
    let mut problems = vec![];
    let mut s = String::new();
    s.push_str(
        "THIRD-PARTY SOFTWARE IN FLUIDCRAFT\n\
         ==================================\n\n\
         FluidCraft itself is licensed under the GNU Affero General Public License v3.0 or later\n\
         (see LICENSE). The programs in this package also contain the open-source components\n\
         listed below. Each is used under the licence stated for it; where a component offers a\n\
         choice of licences (\"MIT OR Apache-2.0\"), FluidCraft uses it under either. The licence\n\
         and notice texts that each component ships follow its entry.\n\n\
         This file is generated by `cargo xtask licenses`.\n\n",
    );
    s.push_str("Components\n----------\n\n");
    for c in crates {
        s.push_str(&format!("  {} {}  ({})\n", c.name, c.version, if c.license.is_empty() { "NO LICENCE STATED" } else { &c.license }));
    }
    let mut needed_standard: BTreeSet<&str> = BTreeSet::new();
    // identical texts (ignoring whitespace) are printed once and referred to afterwards
    let mut printed: BTreeMap<String, String> = BTreeMap::new();
    for c in crates {
        s.push_str(&format!("\n\n{}\n{} {}\n", "=".repeat(78), c.name, c.version));
        s.push_str(&format!("Licence: {}\n", c.license));
        if !c.repository.is_empty() {
            s.push_str(&format!("Source:  {}\n", c.repository));
        }
        if !c.authors.is_empty() {
            s.push_str(&format!("Authors: {}\n", c.authors.join(", ")));
        }
        if c.license.is_empty() {
            problems.push(format!("{} {}: no licence expression", c.name, c.version));
        }
        if c.files.is_empty() {
            let ids = licence_ids(&c.license);
            for id in &ids {
                match STANDARD.iter().find(|(k, _)| k == id) {
                    Some((k, _)) => {
                        needed_standard.insert(k);
                    }
                    None => problems.push(format!("{} {}: ships no licence file and there is no standard text for {id} in xtask/licenses/", c.name, c.version)),
                }
            }
            s.push_str(&format!("(The crate ships no licence file; the standard text of {} is at the end of this file.)\n", ids.join(", ")));
        }
        for f in &c.files {
            let text = fs::read(f).map(|b| String::from_utf8_lossy(&b).replace("\r\n", "\n")).map_err(|e| format!("{}: {e}", f.display()))?;
            let name = f.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
            let key: String = text.split_whitespace().collect::<Vec<_>>().join(" ");
            match printed.get(&key) {
                Some(first) => s.push_str(&format!("\n--- {name} --- same text as {first} above\n")),
                None => {
                    s.push_str(&format!("\n--- {name} ---\n\n{}\n", text.trim_end()));
                    printed.insert(key, format!("{name} of {} {}", c.name, c.version));
                }
            }
        }
    }
    if !needed_standard.is_empty() {
        s.push_str(&format!("\n\n{}\nSTANDARD LICENCE TEXTS\n", "=".repeat(78)));
        for (k, text) in STANDARD.iter().filter(|(k, _)| needed_standard.contains(k)) {
            s.push_str(&format!("\n--- {k} ---\n\n{}\n", text.trim_end()));
        }
    }
    if !problems.is_empty() {
        return Err(format!("third-party licences need attention:\n  {}", problems.join("\n  ")));
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bundled_files_have_their_licence_files() {
        for c in bundled() {
            assert!(!c.files.is_empty() && c.files.iter().all(|f| f.is_file()), "{}: {:?}", c.name, c.files);
        }
    }

    #[test]
    fn licence_ids_of_expressions() {
        assert_eq!(licence_ids("(MIT OR Apache-2.0) AND OFL-1.1 AND Ubuntu-font-1.0"), ["MIT", "Apache-2.0", "OFL-1.1", "Ubuntu-font-1.0"]);
        assert_eq!(licence_ids("MIT/Apache-2.0"), ["MIT", "Apache-2.0"]);
        assert_eq!(licence_ids("Apache-2.0 WITH LLVM-exception"), ["Apache-2.0", "LLVM-exception"]);
    }

    fn crate_without_files(license: &str) -> Crate {
        Crate { name: "dummy".into(), version: "1.0.0".into(), license: license.into(), repository: String::new(), authors: vec![], files: vec![] }
    }

    #[test]
    fn crate_without_licence_file_gets_the_standard_text_of_each_licence() {
        // dispatch2 and the objc2-* crates (macOS only) are "Zlib OR Apache-2.0 OR MIT" and ship no licence file
        let text = render(&[crate_without_files("Zlib OR Apache-2.0 OR MIT")]).expect("each licence id has a standard text");
        for want in ["--- Zlib ---", "--- Apache-2.0 ---", "--- MIT ---", "The origin of this software must not be misrepresented"] {
            assert!(text.contains(want), "missing {want:?}");
        }
    }

    #[test]
    fn crate_without_licence_file_and_without_standard_text_is_a_problem() {
        let err = render(&[crate_without_files("MIT OR Unknown-1.0")]).expect_err("no standard text for Unknown-1.0");
        assert!(err.contains("there is no standard text for Unknown-1.0"), "{err}");
    }
}
