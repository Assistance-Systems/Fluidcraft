## What and why

<!-- One paragraph: what changes for the user, and why. Link the issue it closes, if any. -->

## How it was tested

<!-- Paste the summary lines. Run locally; GitHub does not build on its own. -->
- [ ] `cargo xtask check` passes (or `--fast`, saying which gates were skipped)
- [ ] `cargo xtask validate <affected cases> --tier standard --record` passes, and `cargo xtask status` shows no stale case you touched (commit `results/validation_runs.jsonl` and `validation/STATUS.md`)

## Definition of Done (tick, or write "n/a: why")

**Validation**
- [ ] Solver feature: a case under `validation/<id>/` (case.toml, reference.csv, tolerances.toml, README.md) with a quick-tier run
- [ ] No tolerance loosened without a reason written in this PR
- [ ] VALIDATION.md section added or updated; `cargo xtask catalog` run

**Usability (the product: "a little easier to get right")**
- [ ] The template case runs with the defaults, without touching numerics
- [ ] Tree node with red/yellow/green status and a "next step" hint
- [ ] Field help and a glossary entry for every new term (plain word in the UI, STAR/Fluent synonym in the tooltip)
- [ ] Command palette entry
- [ ] Preflight rule for the typical mistake, with a plain-language fix
- [ ] Every automatic value is transparent: `Resolved{value, source: Auto{rule, inputs} | User, locked}`
- [ ] A command on the shared command layer (GUI and MCP use the same path)
- [ ] A change without GUI work exposes the metadata Studio needs (descriptions, units, auto rules, preflight issues)

**Code**
- [ ] New crate: listed under `clippy_strict` and `fmt_strict` in quality.toml
- [ ] Only my own files formatted (never `cargo fmt --all`)
- [ ] The shared contracts in `case/` used as they are; a change to them proposed in its own PR, not forked
- [ ] AGPL-3.0-or-later; workflows stay `workflow_dispatch` only

## Contributor licence agreement

- [ ] I agree to the [Contributor Licence Agreement](../CLA.md) for this and later contributions (contributors outside the project only)

## Sources (clean-room)

<!-- Papers and public documents used. Never the source code of OpenFOAM or other CFD codes. -->
-
