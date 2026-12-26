<a href="README.md"><img src="site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Contributing to FluidCraft

Thank you for helping. FluidCraft is young, so bug reports, validation cases, documentation and
small fixes are as valuable as new features.

## Ways to help

* **Report a bug** with the bug report template, or from Studio with *Help > Report a problem*. Attach the case file (`*.fluidcraft.toml`) and
  the Output panel text if you can.
* **Check a result against a benchmark you know.** A new validation case (published reference
  data and a documented setup) is one of the most useful contributions.
* **Improve the documentation**: the user guide, the glossary in Studio, the validation pages.
* **Pick an issue** labelled
  [good first issue](https://github.com/Assistance-Systems/fluidcraft/labels/good%20first%20issue) or
  [help wanted](https://github.com/Assistance-Systems/fluidcraft/labels/help%20wanted). Say in the issue
  that you are taking it, so two people do not do the same work.

For a larger change, open an issue first to agree on the approach.

## Clean-room rule (important)

FluidCraft is written from scratch so that it can be offered under more than one licence.
**Do not copy, paraphrase or translate source code from OpenFOAM or any other CFD code**, not
even short excerpts, and do not read such code while writing the matching part of FluidCraft.
Work from papers, textbooks and public documents, and cite them in the pull request's
"Sources" section and in the code where a formula comes from. NASA TMR's
`ChangesToOpenFOAM.pdf` and similar documents that quote solver source are off limits too.

**AI agents.** Most of FluidCraft is written by AI coding agents, and you are welcome to use them
too. The same rules apply to their output, and you answer for it as for your own work: tell the
agent to work from papers and public documents, not from other CFD codes; check that the sources
it cites exist and say what the code claims; and run the checks below before you open the pull
request.

## Contributor licence agreement

FluidCraft is offered under the AGPL and, on request, under a commercial licence. To keep that
possible, every contributor agrees to the [Contributor Licence Agreement](CLA.md) once. You keep
the copyright to your contribution; you grant the project the right to distribute it under the
AGPL and under other licences. Tick the CLA box in the pull request template to agree.

## Development setup

```sh
git clone https://github.com/Assistance-Systems/fluidcraft
cd fluidcraft
cargo run --release -p fluidcraft-studio      # the desktop app
cargo test -p fluidcraft                       # the LBM core tests
cargo xtask check --fast                       # the quality gates
cargo xtask validate --tier quick              # the quick validation suite
```

On Linux, Studio needs a Vulkan driver and `libxkbcommon-x11`.

The workspace has one crate per area: `studio/` (the app), `api/` (the command layer that Studio,
scripts and agents share), `fv/` (finite volume), `mesh/`, `case/` (shared contracts), `advisor/`,
`motion/`, `overset/`, `waves/`, `report/`, `post/`, `particles/`, `acoustics/`, `fsi/`, `mcp/`,
`xtask/` (the `cargo xtask` developer tasks), and the LBM core in `src/`.

## Pull requests

* Keep a pull request to one change, and describe what changes for the user.
* Run `cargo xtask check` (or `--fast`) and the validation cases your change touches, and paste
  the summary lines in the pull request. **GitHub Actions do not run on their own** in this
  repository: every workflow is started by hand (`workflow_dispatch`). Do not add `push`,
  `pull_request` or `schedule` triggers; `cargo xtask check` rejects them. The CI workflow runs the
  tests of `fluidcraft`, `fv` and `mesh` on Linux, Windows and macOS. Give it the names of other
  packages to run theirs instead, such as `fluidcraft-case fluidcraft-api`.
* Tests that compare a run's fingerprint (a hash of every bit of its fields) with a stored one
  compare it only where the maths library gives the reference machine's bits (Linux x86-64, glibc
  2.39, a CPU with FMA and AVX2), and elsewhere check that the run repeats. On the reference
  machine set `FLUIDCRAFT_GOLDEN=require` (the only value it takes; any other non-empty value is
  an error), so that a library update fails the tests instead of skipping the comparison. The
  rules, and how to retake a fingerprint, are in `fv/tests/golden/mod.rs`.
* A solver feature comes with a validation case under `validation/<id>/` (case.toml,
  reference.csv, tolerances.toml, README.md). `cargo xtask new-case <id>` makes the skeleton.
  Never loosen a tolerance without a reason written in the pull request.
* Format only the files you changed (`rustfmt <file>`); do not run `cargo fmt --all`.
* New source files carry the licence `AGPL-3.0-or-later` (crates inherit it from the workspace).
* Write for users: plain words in the interface, with the STAR-CCM+ or Fluent term in the tooltip.

## Questions

Ask in [GitHub Discussions](https://github.com/Assistance-Systems/Fluidcraft/discussions); it is
also the place to show what you made. Bugs go in issues (or Studio's *Help > Report a problem*).
For commercial licensing, write to contact@fluidcraft.io.
