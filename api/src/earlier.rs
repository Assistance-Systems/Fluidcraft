// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a run that goes on from a restart file takes along of the run that saved it: the values of its reports and its
//! residuals up to there. Its curves begin where the flow began, and what is judged over the end of a run is judged over
//! all of it, as if it had been made in one go. After a change of the set-up it takes nothing along: the flow becomes
//! another one from there on, and the curves begin with that.

use std::path::Path;

use fluidcraft::case::Case;
use fluidcraft::tunnel::Sample;
use fluidcraft_case::results::RunWriter;

use crate::changes::{Bears, Changed};
use crate::report::StoredRun;
use crate::run::{written, ResidualRow, RunEvent};
use crate::runs::{self, Files};
use crate::session::Session;
use crate::surface_reports::{line_of, Started};

/// The values and the residuals of a run up to a restart file it saved ([`Session::earlier`]).
#[derive(Clone, Debug, Default)]
pub struct Earlier {
    pub samples: Vec<Sample>,
    pub residuals: Vec<ResidualRow>,
    /// They begin where the flow began, and nothing but when the run stops was changed since: the run started afresh, or has
    /// those of the run it went on from as well.
    pub whole: bool,
    /// The last step of the run, and the stopping criterion that ended it there, which the case has still.
    pub ended: Option<(usize, String)>,
}

impl Earlier {
    /// Those up to `step`, the restart file's.
    pub fn up_to(mut self, step: usize) -> Earlier {
        self.samples.retain(|s| s.step <= step);
        self.residuals.retain(|r| r.step <= step);
        self
    }

    /// The first of the samples that the stopping criteria of the run judge it by. With other numerics an answer that had
    /// settled is on its way to another one: what it did before the change does not tell that it holds still.
    pub(crate) fn judged(&self) -> usize {
        if self.whole {
            return 0;
        }
        self.samples.len()
    }

    /// Put them in the folder of the run that takes them along, before a line of its own: `started` and `courant` as
    /// [`line_of`] has them. (The values in `reports.csv` are written by [`crate::surface_reports::rewrite_values`].)
    pub(crate) fn write(&self, w: &mut RunWriter, started: &Started, courant: bool, sink: &dyn Fn(RunEvent)) {
        w.manifest.whole = self.whole;
        for s in &self.samples {
            let r = w.sample(s.step as u64, s.time, &line_of(s, started, courant));
            written(w, "samples.csv", r, sink);
        }
        for r in &self.residuals {
            let r = w.residuals(&r.line());
            written(w, "residuals.csv", r, sink);
        }
        let r = w.write_manifest();
        written(w, "run.json", r, sink);
    }
}

impl Session {
    /// What a run of the session's case takes along that goes on from the restart file `file`. None for a file that is in no
    /// run's folder, and for one of a run with another set-up: only how the flow is solved, and for how long, may have been
    /// changed since.
    pub(crate) fn earlier(&self, file: &Path) -> Option<Earlier> {
        let mut st = StoredRun::load(fluidcraft_case::restart::run_of(file)?).ok()?;
        runs::move_with_the_case(self, &mut st);
        let changed = runs::changed((&st.case, &Files::of(&st.manifest)), (&self.case, &self.files()), &[]);
        if !changed.iter().all(Changed::how) {
            return None;
        }
        // (values of a point or a plane that was moved since are put aside)
        st.follow(&self.case);
        let read = self.case.residual_normalisation();
        st.residuals.iter_mut().for_each(|r| r.read = read);
        let m = &st.manifest;
        // (with other numerics a flow that had settled can go on to another one)
        let as_it_was = changed.iter().all(|c| c.bears == Bears::Length);
        let ended = runs::ended_by(m, &st.case, &self.case).filter(|_| as_it_was).map(|by| (m.steps as usize, by));
        Some(Earlier { whole: as_it_was && (m.resumed_from.is_none() || m.whole), ended, samples: st.samples, residuals: st.residuals })
    }

    /// Why the session's case cannot go on from the restart file `file`: it has another mesh than the run that saved it. In
    /// words, with what was changed since and how to get that run's set-up back. None where the two have the same mesh, and
    /// where that cannot be told, as for a file that is in no run's folder: the run finds out.
    pub(crate) fn meshed_otherwise(&self, file: &Path) -> Option<String> {
        let mut st = StoredRun::load(fluidcraft_case::restart::run_of(file)?).ok()?;
        runs::move_with_the_case(self, &mut st);
        let changed = runs::changed((&st.case, &Files::of(&st.manifest)), (&self.case, &self.files()), &[]);
        let told: Vec<String> = changed.iter().filter(|c| !c.how()).map(Changed::text).collect();
        let mesh = |c: &Case| Some(crate::mesh::recipe(c, &c.solver.mesh, None).ok()?.inputs());
        if told.is_empty() || mesh(&st.case)? == mesh(&self.case)? {
            return None;
        }
        let run = st.manifest.run;
        // (a file of another case's run has a set-up that the case's own runs do not hold)
        let own = self.latest_restart(Some(run)).is_ok_and(|(_, info, _)| info.path.parent() == file.parent());
        let back = format!("To go on with it, give the case its set-up back: version.restore {{\"name\": \"run {run}\"}}, or Use its set-up in Studio's table of runs. ");
        Some(format!(
            "run {run} had another mesh than the case has now, and its flow does not fit there. Changed since: {}. {}With the case as it is now, start a new run (run.start)",
            told.join("; "),
            if own { &back } else { "" }
        ))
    }
}
