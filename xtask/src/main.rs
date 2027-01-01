// SPDX-License-Identifier: AGPL-3.0-or-later
//! `cargo xtask`: developer tasks for FluidCraft.
//!
//! * `cargo xtask validate`: run the validation suite in `validation/` and check every metric
//!   against its tolerance band.
//! * `cargo xtask check`: the quality gates (tests per crate, clippy, formatting of new crates,
//!   quick validation).
//! * `cargo xtask new-case <id>`: scaffold a validation case from the template.
//! * `cargo xtask catalog`: regenerate the case table in `validation/README.md`.
//! * `cargo xtask status` / `record`: the validation ledger (results/validation_runs.jsonl).
//! * `cargo xtask docs`: the user documentation and the generated parts of the Windows package.
//! * `cargo xtask licenses`: THIRD_PARTY_LICENSES.txt for a package.
//!
//! Everything runs locally. Nothing here is started by GitHub on its own: the CI workflow
//! calls the same commands, and only when started by hand.

mod case;
mod check;
mod docs;
mod ledger;
mod licenses;
mod validate;

use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "\
cargo xtask <command>

  validate [ID[:RUN] ...] [--tier quick|standard|full] [--gpu] [--record] [--list]
      Run validation cases (default: every case at the quick tier) and check each metric
      against validation/<id>/tolerances.toml. ID:RUN is one run of a case, whatever its
      tier (--list names them). --record appends the raw solver results to
      results/validation.jsonl and the verdicts to results/validation_runs.jsonl.
  check [--fast] [--no-validate]
      Quality gates: tests per crate, clippy, rustfmt on strict crates, quick validation.
      --fast skips the slow end-to-end tests (api, mcp) and the GPU build.
  new-case <id> [--solver lbm|fv|...] [--title \"...\"]
      Create validation/<id>/ from validation/_template/.
  catalog
      Rewrite the case table in validation/README.md from the case.toml files.
  status [--run] [--tier quick|standard|full] [--gpu] [--no-write]
      The validation ledger: which cases have run, with what result, which are stale (code
      changed since the last run) or never run. Writes validation/STATUS.md. --run runs the
      stale and never-run cases and records them.
  record <ID ...> --verdict PASS|FAIL|\"known gap\" --note \"...\" [--tier T] [--gpu]
      Put a run done by hand (cargo test, another machine) into results/validation_runs.jsonl.
  docs [--out DIR] [--version V]
      User documentation (HTML) and the generated package folders validation/ and tests/,
      from docs/user-guide.md, VALIDATION.md and validation/. Used by scripts/package-windows.sh.
  licenses [--target TRIPLE] [--out FILE]
      THIRD_PARTY_LICENSES.txt: every crate compiled into the shipped programs for that
      target, with its licence and notice texts. Used by the packaging.
";

pub fn root() -> PathBuf {
    // xtask/ sits directly under the workspace root
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).parent().unwrap().to_path_buf()
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // wherever it stands: the gates and the suite take from minutes to hours
    if flag(&args, "--help") || flag(&args, "-h") {
        print!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    let rest = if args.is_empty() { &[][..] } else { &args[1..] };
    let ok = match args.first().map(String::as_str) {
        Some("validate") => validate::main(rest),
        Some("check") => check::main(rest),
        Some("new-case") => case::new_case(rest),
        Some("catalog") => case::catalog(),
        Some("docs") => docs::main(rest),
        Some("status") => ledger::status(rest),
        Some("record") => ledger::record_cmd(rest),
        Some("licenses") => licenses::main(rest),
        _ => {
            eprint!("{USAGE}");
            return ExitCode::from(2);
        }
    };
    match ok {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}

/// Value of `--name value` in `args`.
pub fn opt<'a>(args: &'a [String], name: &str) -> Option<&'a str> {
    args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).map(String::as_str)
}

pub fn flag(args: &[String], name: &str) -> bool {
    args.iter().any(|a| a == name)
}

/// Positional arguments: everything that is not a `--flag` or the value of an option.
pub fn positional(args: &[String], options_with_value: &[&str]) -> Vec<String> {
    let mut out = Vec::new();
    let mut skip = false;
    for a in args {
        if skip {
            skip = false;
            continue;
        }
        if options_with_value.contains(&a.as_str()) {
            skip = true;
        } else if !a.starts_with("--") {
            out.push(a.clone());
        }
    }
    out
}
