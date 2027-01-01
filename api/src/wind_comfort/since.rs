// SPDX-License-Identifier: AGPL-3.0-or-later
//! What was changed in a case since the wind from its directions was run: why none of them counts for the case as it
//! stands, and has to be run again.

use super::{first_stem, Known, Measured};
use crate::changes::Changed;
use crate::mesh::Digest;
use crate::runs::{self, Files};
use fluidcraft::case::Case;
use fluidcraft::wind_comfort::WindPlan;
use fluidcraft_case::wind_comfort::WindComfort;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use std::time::SystemTime;

/// The case that a direction was run for, as it was before it was turned to that wind: kept with what was measured.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Basis {
    /// The name of the file it is saved in: others can keep their studies in the same folder.
    file: Option<String>,
    /// The case, as a case file has it.
    case: String,
    /// The digests of what it read from files.
    read: Files,
}

impl Basis {
    /// That of the study `plan` of `case`, which is saved in `file`.
    pub(super) fn of(plan: &WindPlan, case: &Case, file: Option<&Path>) -> Basis {
        let mut c = case.clone();
        // (the wind of the place does not matter to the runs, and takes room)
        c.wind_comfort.iter_mut().for_each(|w| w.climate = None);
        Basis { file: file.and_then(runs::file_name), case: c.to_toml().unwrap_or_default(), read: files(plan, case) }
    }
}

/// The digests of what `case` reads from files, its parts as `plan` has them.
fn files(plan: &WindPlan, case: &Case) -> Files {
    Files { shape: Some(Digest::default().tris(&plan.surface).hex()), others: runs::other_files(case) }
}

impl Known {
    /// What was changed in `case`, the study's, which is saved in `file`, since the newest of its directions was run. Empty
    /// when one of them has been run for the case as it stands, and when none is known to have been run before.
    pub fn changed(&self, case: &Case, file: Option<&Path>) -> Vec<Changed> {
        let before = file.filter(|_| self.measured.iter().all(Option::is_none)).and_then(|f| self.newest(f));
        let Some((then, was)) = before else { return vec![] };
        // the study runs the wind from everywhere: what is told is how the buildings stand, and not where the case's own
        // wind comes from
        let without = |c: &Case| Case { wind_comfort: Some(WindComfort { y_axis: Some(0.0), ..Default::default() }), ..c.clone() };
        let mut all = runs::changed((&without(&then), &was), (&without(case), &files(&self.plan, case)), &runs::watched(case, &[]));

        let (was, now) = (then.wind_comfort.unwrap_or_default(), &self.plan.settings);
        for (what, a, b, unit) in [
            ("Y axis points to", was.y_axis, now.y_axis, "°"),
            ("Height above the ground", was.height, now.height, " m"),
            ("Spacing of the map", was.spacing, now.spacing, " m"),
        ] {
            let words = |v: Option<f64>| v.map_or_else(|| "automatic".to_string(), |v| format!("{v}{unit}"));
            if a != b {
                all.push(Changed::new(what, words(a), words(b)));
            }
        }
        if was.area != now.area {
            all.push(Changed::said("Area of the map"));
        }
        all
    }

    /// The case in `file` as it was when the newest of its directions was run, and what it read from files then.
    fn newest(&self, file: &Path) -> Option<(Case, Files)> {
        let firsts: Vec<String> = self.plan.bearings.iter().map(|b| first_stem(*b) + "-").collect();
        let is_one = |name: &str| name.ends_with(".json") && firsts.iter().any(|f| name.starts_with(f));
        let files = self.folders.iter().filter_map(|f| std::fs::read_dir(f).ok()).flatten().flatten();
        let written = |e: std::fs::DirEntry| Some((e.metadata().ok()?.modified().ok()?, e.path()));
        let mut all: Vec<(SystemTime, PathBuf)> = files.filter(|e| e.file_name().to_str().is_some_and(is_one)).filter_map(written).collect();
        all.sort();
        // (a file that is gone has another name now)
        let its_own = |name: &str| runs::file_name(file).as_deref() == Some(name) || !file.with_file_name(name).is_file();
        all.into_iter().rev().find_map(|(_, found)| {
            let m: Measured = serde_json::from_slice(&std::fs::read(found).ok()?).ok()?;
            let basis = m.basis.filter(|b| b.file.as_deref().is_some_and(its_own))?;
            Some((Case::from_toml(&basis.case).ok()?, basis.read))
        })
    }
}
