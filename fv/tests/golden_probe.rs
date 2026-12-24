// SPDX-License-Identifier: AGPL-3.0-or-later
//! The maths library probe of `golden/mod.rs` lists every maths function that the solver crates call.
//! A call of a function the probe does not list fails here: such a function could differ between
//! machines without the stored fingerprints' machine check noticing, so the list must not go stale.
//! It also checks that `FLUIDCRAFT_GOLDEN` takes only the values the module documents.

mod golden;

use std::fs;
use std::path::{Path, PathBuf};

/// The methods of `f64` that are, or are built on, a maths library function. sqrt, abs, floor, round,
/// mul_add and the like are exact and need no probe.
const LIBM: [&str; 26] = [
    "exp", "exp2", "exp_m1", "ln", "ln_1p", "log", "log2", "log10", "powf", "powi", "sin", "cos", "tan", "sin_cos", "asin", "acos", "atan", "atan2", "sinh", "cosh", "tanh",
    "asinh", "acosh", "atanh", "hypot", "cbrt",
];

/// The crates whose sources the fingerprinted runs execute (fv and what it uses), and particles and fsi,
/// whose tests probe through the same module.
const CRATES: [&str; 7] = ["fv", "case", "mesh", "motion", "waves", "particles", "fsi"];

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            rust_files(&path, out);
        } else if path.extension().is_some_and(|e| e == "rs") {
            out.push(path);
        }
    }
}

/// The name of a probe without its note ("powf (whole exponent)" is a probe of powf).
fn function(probe: &str) -> &str {
    probe.split(' ').next().unwrap()
}

#[test]
fn every_maths_function_the_solver_crates_call_is_probed() {
    let probed: Vec<&str> = golden::PROBES.iter().map(|p| function(p.name)).collect();
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut files = Vec::new();
    for name in CRATES {
        rust_files(&root.join(name).join("src"), &mut files);
    }
    rust_files(&root.join("fv").join("tests"), &mut files);
    let mut missing = Vec::new();
    for file in &files {
        let rel = file.strip_prefix(root).unwrap().to_string_lossy().replace('\\', "/");
        if rel == "fv/tests/golden/mod.rs" || rel == "fv/tests/golden_probe.rs" {
            continue;
        }
        for (n, line) in fs::read_to_string(file).unwrap().lines().enumerate() {
            if line.trim_start().starts_with("//") {
                continue;
            }
            for m in LIBM.iter().filter(|m| !probed.contains(m)) {
                if line.contains(&format!(".{m}(")) || line.contains(&format!("f64::{m}(")) {
                    missing.push(format!("{rel}:{}: {m}", n + 1));
                }
            }
        }
    }
    assert!(missing.is_empty(), "maths functions that PROBES in fv/tests/golden/mod.rs does not list (add them and retake the REFERENCE table):\n{}", missing.join("\n"));
}

#[test]
fn the_probes_are_distinct_maths_functions() {
    let mut names: Vec<&str> = golden::PROBES.iter().map(|p| p.name).collect();
    for name in &names {
        assert!(LIBM.contains(&function(name)), "{name} is not a maths function in LIBM");
    }
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), golden::PROBES.len(), "a probe is listed twice");
}

#[test]
fn the_switch_is_unset_empty_or_require_and_nothing_else() {
    use std::env::VarError::{NotPresent, NotUnicode};
    assert_eq!(golden::parse_switch(Err(NotPresent)), Ok(false));
    assert_eq!(golden::parse_switch(Ok(String::new())), Ok(false));
    assert_eq!(golden::parse_switch(Ok("require".into())), Ok(true));
    for wrong in ["Require", "REQUIRE", "required", "1", "true", "0", "off", "skip", "require ", " require"] {
        let message = golden::parse_switch(Ok(wrong.into())).unwrap_err();
        assert!(message.contains("FLUIDCRAFT_GOLDEN") && message.contains(&format!("{wrong:?}")) && message.contains("\"require\""), "{wrong:?} gave: {message}");
    }
    let message = golden::parse_switch(Err(NotUnicode("require".into()))).unwrap_err();
    assert!(message.contains("not Unicode"), "a value that is not Unicode gave: {message}");
}
